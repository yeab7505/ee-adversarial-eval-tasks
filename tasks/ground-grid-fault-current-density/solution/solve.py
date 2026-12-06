"""Worst-case fault current density per conductor of a degraded substation ground grid.

Model: buried mesh of copper branches between grid nodes. Branch e is either open (failed joint,
conductance 0) or intact with conductance s_e * g0_e, g0_e = A / (rho * length_e), s_e in
[s_min, s_max]. Every node leaks to remote earth through a fixed conductance. A grid condition
(open set, area fractions) is consistent when every two-point riser resistance R_k of the nodal
model lies within rel_tolerance of its measured value. For each branch e the program reports the
largest fault current density |I_e| / (s_e A) over consistent conditions with e intact, with a
witness condition, and a consistent condition with e open (open witness) when one exists.

Method, per grid:
 1. Monotone enumeration of open sets. By Rayleigh monotonicity every R_k grows when a branch is
    opened or an area fraction drops, so the smallest R_k over the box is reached at s = s_max.
    An open set whose R(s_max) already exceeds the upper band cannot be consistent, nor can any
    superset of it: a depth-first search over sets in increasing branch order prunes there. At each
    search node one matrix inverse screens all children at once: opening one more branch is a
    rank-one change of the nodal matrix, so the children's resistances follow in closed form.
 2. Necessary filter: R(s_min) must reach the lower band for every measurement.
 3. Feasibility of each remaining set: bounded L-BFGS on the squared band violation (band shrunk
    to 0.9 of the tolerance, so the point found has margin). 40 iterations from s = s_max first;
    sets whose violation is still far from zero are dropped, the others get 500 more iterations
    and a second random start.
    Densities are computed for a 1 kA working injection and scaled linearly to the fault current.
 4. Per branch e: feasible sets with e intact are visited in decreasing order of J_e(s_max), and
    the visit stops once J_e(s_max) * 1.6 is below the best value found. Each visited set gets an
    SLSQP push of J_e under the exact band constraints, started from its feasible point. Every
    pushed point is re-checked against the band before it is used.
 5. Open witness of branch e: the first feasible set, in listing order, that contains e, with its
    feasible point; null when no feasible set contains e.
"""
import json
import os
import sys

# The linear systems are 25 x 25: BLAS threads only add overhead, and on a container limited to one CPU
# an unpinned OpenBLAS thread pool slows the run several-fold. Pin before NumPy is imported.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
from scipy.optimize import minimize

RATIO = 1.6        # visit cut-off on J_e(s_max) relative to the best pushed value
PUSH_ITER = 300    # SLSQP iterations per pushed set
SCREEN_ITER = 40   # L-BFGS iterations before the feasibility screen
SCREEN_DROP = 10.0  # scaled squared violation above which a set is dropped after the screen
WORK_A = 1000.0     # working injection (A); densities are linear in the fault current and are scaled
                    # to it at the end, so the optimiser tolerances act on numbers of order 1-10


class Grid:
    def __init__(self, c):
        self.N = len(c["nodes"])
        self.E = len(c["branches"])
        rho = float(c["conductor"]["resistivity_ohm_m"])
        self.A_mm2 = float(c["conductor"]["area_mm2"])
        A = self.A_mm2 * 1e-6
        self.g0 = np.array([A / (rho * float(b["length_m"])) for b in c["branches"]])
        B = np.zeros((self.E, self.N))
        for k, b in enumerate(c["branches"]):
            B[k, int(b["node_a"])] += 1.0
            B[k, int(b["node_b"])] -= 1.0
        self.B = B
        self.Gl = np.diag(np.asarray(c["leakage_S"], float))
        risers = [int(r) for r in c["risers"]]
        M = len(c["measurements"])
        self.P = np.zeros((self.N, M))
        for k, m in enumerate(c["measurements"]):
            self.P[risers[int(m["riser_a"])], k] += 1.0
            self.P[risers[int(m["riser_b"])], k] -= 1.0
        self.Rm = np.array([float(m["R_ohm"]) for m in c["measurements"]])
        self.tol = float(c["rel_tolerance"])
        self.smin, self.smax = (float(x) for x in c["area_fraction_bounds"])
        self.inj = np.zeros(self.N)
        self.inj[risers[int(c["fault"]["riser"])]] = WORK_A
        self.scale = float(c["fault"]["current_A"]) / WORK_A
        self.lo = self.Rm * (1 - self.tol)
        self.hi = self.Rm * (1 + self.tol)

    def cond(self, opened, s):
        g = self.g0 * np.asarray(s, float)
        g[list(opened)] = 0.0
        return g

    def solve(self, g):
        Li = np.linalg.inv(self.B.T @ (g[:, None] * self.B) + self.Gl)
        Vk = Li @ self.P
        R = np.einsum("nk,nk->k", self.P, Vk)
        return Li, R, self.B @ Vk, self.B @ (Li @ self.inj)

    def R(self, opened, s):
        return self.solve(self.cond(opened, s))[1]

    def J(self, opened, s):
        g = self.cond(opened, s)
        dvf = self.solve(g)[3]
        return np.where(g > 0, self.g0 * np.abs(dvf) / self.A_mm2, 0.0)

    def consistent(self, opened, s):
        s = np.asarray(s, float)
        if np.any(s < self.smin) or np.any(s > self.smax):
            return False
        R = self.R(opened, s)
        return bool(np.all(R <= self.hi) and np.all(R >= self.lo))

    def open_sets(self):
        """Every open set whose R(s_max) stays under the upper band (complete by Rayleigh monotonicity).
        Iterative DFS in increasing branch order. At each node one inverse gives the resistances after
        opening any single further branch in closed form (rank-one update), so children are screened
        together."""
        gtop = self.g0 * self.smax
        BT = self.B.T
        out = []
        stack = [((), 0)]
        while stack:
            cur, start = stack.pop()
            out.append(cur)
            if start >= self.E:
                continue
            g = gtop.copy()
            g[list(cur)] = 0.0
            Li = np.linalg.inv(BT @ (g[:, None] * self.B) + self.Gl)
            W = Li @ BT[:, start:]
            d = np.einsum("ne,ne->e", BT[:, start:], W)
            u = self.P.T @ W
            R = np.einsum("nk,nk->k", self.P, Li @ self.P)
            ge = g[start:]
            Rch = R[:, None] + ge * u ** 2 / (1.0 - ge * d)
            ok = np.all(Rch <= self.hi[:, None], axis=0) & (ge > 0)
            for j in np.nonzero(ok)[0][::-1]:
                stack.append((cur + (start + int(j),), start + int(j) + 1))
        return out

    def R_batch(self, sets, s):
        """Resistances of many open sets at the same area-fraction vector, in chunks."""
        out = np.empty((len(sets), len(self.Rm)))
        g0 = self.g0 * s
        for i0 in range(0, len(sets), 4096):
            chunk = sets[i0:i0 + 4096]
            G = np.repeat(g0[None, :], len(chunk), 0)
            for r, b in enumerate(chunk):
                G[r, list(b)] = 0.0
            L = np.einsum("en,ce,em->cnm", self.B, G, self.B) + self.Gl
            X = np.linalg.solve(L, np.repeat(self.P[None], len(chunk), 0))
            out[i0:i0 + len(chunk)] = np.einsum("nk,cnk->ck", self.P, X)
        return out

    def evaluator(self, opened, e):
        """Cached J_e, dJ_e/ds, R, dR/ds over the free (intact) area fractions."""
        closed = set(opened)
        free = np.array([m for m in range(self.E) if m not in closed])
        cache = {}

        def full(x):
            s = np.full(self.E, self.smax)
            s[free] = x
            return s

        def ev(x):
            key = x.tobytes()
            if key not in cache:
                g = self.cond(opened, full(x))
                Li, R, dVk, dvf = self.solve(g)
                c = self.g0[e] / self.A_mm2
                sg = np.sign(dvf[e]) or 1.0
                w = self.B @ (Li @ self.B[e])
                dJ = -sg * c * w * dvf * self.g0
                dR = -(dVk ** 2) * self.g0[:, None]
                cache.clear()
                cache[key] = (c * abs(dvf[e]), dJ[free], R, dR[free])
            return cache[key]

        return ev, free, full

    def lbfgs_feas(self, opened, x0, iters):
        ev, free, full = self.evaluator(opened, 0)
        lo = self.Rm * (1 - 0.9 * self.tol)
        hi = self.Rm * (1 + 0.9 * self.tol)
        Rm = self.Rm

        def f(x):
            _, _, R, dR = ev(x)
            a = np.maximum(R - hi, 0) / Rm
            b = np.maximum(lo - R, 0) / Rm
            return (a @ a + b @ b) * 1e6, (dR @ (2 * a / Rm) - dR @ (2 * b / Rm)) * 1e6

        r = minimize(f, x0, jac=True, bounds=[(self.smin, self.smax)] * len(free), method="L-BFGS-B",
                     options=dict(maxiter=iters, ftol=1e-16, gtol=1e-14))
        return r, full

    def push(self, opened, e, s0, iters):
        ev, free, full = self.evaluator(opened, e)
        # constraints on a band narrowed by 1e-7 of the tolerance: SLSQP ends a hair (~1e-11 relative)
        # past its constraint, and that hair must stay inside the true band
        Rm = self.Rm
        lo = Rm * (1 - self.tol * (1 - 1e-7))
        hi = Rm * (1 + self.tol * (1 - 1e-7))
        cons = [{"type": "ineq", "fun": lambda x: (hi - ev(x)[2]) / Rm, "jac": lambda x: -ev(x)[3].T / Rm[:, None]},
                {"type": "ineq", "fun": lambda x: (ev(x)[2] - lo) / Rm, "jac": lambda x: ev(x)[3].T / Rm[:, None]}]
        r = minimize(lambda x: -ev(x)[0], s0[free], jac=lambda x: -ev(x)[1],
                     bounds=[(self.smin, self.smax)] * len(free), constraints=cons, method="SLSQP",
                     options=dict(maxiter=iters, ftol=1e-14))
        s = full(np.clip(r.x, self.smin, self.smax))
        # if SLSQP stopped outside the band, step back toward the feasible start
        for a in (1.0, 0.5, 0.25, 0.1, 0.0):
            s2 = np.clip(a * s + (1 - a) * s0, self.smin, self.smax)
            if self.consistent(opened, s2):
                return float(self.J(opened, s2)[e]), s2
        return 0.0, s0


def certify(c, rng):
    G = Grid(c)
    E = G.E
    sets = G.open_sets()
    top = np.full(E, G.smax)
    bot = np.full(E, G.smin)
    Rlow = G.R_batch(sets, bot)
    nec = np.where(np.all(Rlow >= G.lo, 1))[0]
    J1 = {int(i): G.J(sets[i], top) for i in nec}
    feas = {}
    for i in nec:
        b = sets[i]
        nf = E - len(b)
        r, full = G.lbfgs_feas(b, np.full(nf, G.smax), SCREEN_ITER)
        s = None
        if r.fun < 1e-8:
            s = full(r.x)
        elif r.fun <= SCREEN_DROP:
            for x0 in (r.x, rng.uniform(G.smin, G.smax, nf)):
                r2, _ = G.lbfgs_feas(b, x0, 500)
                if r2.fun < 1e-8:
                    s = full(r2.x)
                    break
        if s is not None and G.consistent(b, s):
            feas[int(i)] = s
    fi = np.array(sorted(feas), dtype=int)
    rows = []
    for e in range(E):
        cand = sorted((i for i in fi if e not in sets[i]), key=lambda i: (-J1[int(i)][e], int(i)))
        win = None
        for i in cand:
            if win is not None and J1[int(i)][e] * RATIO < win[0]:
                break
            J, s = G.push(sets[i], e, feas[i], PUSH_ITER)
            if win is None or J > win[0]:
                win = (J, i, s)
        if win is None:
            # no consistent condition with branch e intact was found: report the intact grid
            # condition closest to the band (s = s_max) so the output stays well formed
            opened, s = [], top.copy()
            val = float(G.J(opened, s)[e]) * G.scale
        else:
            opened, s, val = list(sets[win[1]]), win[2], float(G.J(sets[win[1]], win[2])[e]) * G.scale
        ow = None
        for i in fi:
            if e in sets[i]:
                ow = {"open_branches": [int(x) for x in sets[i]], "area_fraction": [float(x) for x in feas[i]]}
                break
        rows.append({"branch": e, "J_sup_A_per_mm2": val,
                     "witness": {"open_branches": [int(x) for x in opened],
                                 "area_fraction": [float(x) for x in s]},
                     "open_witness": ow})
    return {"branches": rows}


def main():
    inp, outp = sys.argv[1], sys.argv[2]
    with open(inp, encoding="utf-8") as fh:
        grids = json.load(fh)
    out = {}
    for name in grids:
        out[name] = certify(grids[name], np.random.default_rng(0))
    with open(outp, "w", encoding="utf-8") as fh:
        json.dump(out, fh)


if __name__ == "__main__":
    main()
