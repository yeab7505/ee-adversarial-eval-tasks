"""Reference suprema of the branch fault current density, independent of solution/solve.py.

usage: python reference_bounds.py HELDOUT.json OUT.json

For each grid:
 1. Exhaustive monotone enumeration of open sets. Rayleigh monotonicity: every two-point resistance
    R_k grows when a branch opens or an area fraction drops. A set whose R(s = 1) already exceeds the
    upper band, and every superset of it, is inconsistent; depth-first search over sets in increasing
    branch order prunes there. Every other set is listed.
 2. Necessary filter R(s = 1) >= s_min * lower band (a loose bound on R(s_min)).
 3. Feasibility of every listed set: bounded L-BFGS (500 iterations) on the squared violation of the
    band shrunk to 0.9 of the tolerance, from s = 1 and, if that fails, from one random start. No
    early screen: every set gets the full budget.
 4. Per branch e: every feasible set with e intact gets a 300-iteration SLSQP push of J_e under the
    exact band constraints, from its feasible point (no cut-off: all of them are pushed).
 5. Open witness of branch e: the first feasible set, in listing order, that contains e, with its
    feasible point; null when no feasible set contains e.

Densities are computed for a 1 kA working injection and scaled linearly to the grid's fault current
(the nodal model is linear in the injection; witnesses do not depend on the current).
The script shares no code with solve.py: it uses its own model class and its own search loop.
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import minimize

WORK_A = 1000.0


class Case:
    def __init__(self, c):
        self.N = len(c["nodes"])
        self.E = len(c["branches"])
        rho = c["conductor"]["resistivity_ohm_m"]
        A = c["conductor"]["area_mm2"] * 1e-6
        self.A_mm2 = c["conductor"]["area_mm2"]
        self.g0 = np.array([A / (rho * b["length_m"]) for b in c["branches"]])
        ea = np.array([b["node_a"] for b in c["branches"]])
        eb = np.array([b["node_b"] for b in c["branches"]])
        B = np.zeros((self.E, self.N))
        B[np.arange(self.E), ea] = 1
        B[np.arange(self.E), eb] = -1
        self.B = B
        self.gl = np.array(c["leakage_S"])
        r = c["risers"]
        self.bk = np.zeros((self.N, len(c["measurements"])))
        for k, m in enumerate(c["measurements"]):
            self.bk[r[m["riser_a"]], k] = 1
            self.bk[r[m["riser_b"]], k] = -1
        self.Rm = np.array([m["R_ohm"] for m in c["measurements"]])
        self.tol = c["rel_tolerance"]
        self.smin, self.smax = c["area_fraction_bounds"]
        self.scale = c["fault"]["current_A"] / WORK_A
        self.ef = np.zeros(self.N)
        self.ef[r[c["fault"]["riser"]]] = WORK_A
        self.lo, self.hi = self.Rm * (1 - self.tol), self.Rm * (1 + self.tol)

    def g(self, brk, s):
        g = (self.g0 * np.asarray(s, float)).copy()
        g[list(brk)] = 0
        return g

    def solve(self, g):
        Li = np.linalg.inv(self.B.T @ (g[:, None] * self.B) + np.diag(self.gl))
        Vk = Li @ self.bk
        R = np.einsum("nk,nk->k", self.bk, Vk)
        return Li, R, self.B @ Vk, self.B @ (Li @ self.ef)

    def R(self, brk, s):
        return self.solve(self.g(brk, s))[1]

    def J(self, brk, s):
        g = self.g(brk, s)
        dvf = self.solve(g)[3]
        return np.where(g > 0, self.g0 * np.abs(dvf) / self.A_mm2, 0.0)

    def check(self, brk, s, slack=1e-9):
        s = np.asarray(s, float)
        if np.any(s < self.smin - 1e-12) or np.any(s > self.smax + 1e-12):
            return False
        R = self.R(brk, s)
        return bool(np.all(R <= self.hi * (1 + slack)) and np.all(R >= self.lo * (1 - slack)))

    def dfs_sets(self):
        E = self.E
        ones = np.ones(E)
        out = []

        def rec(Bl, start):
            out.append(tuple(Bl))
            for e in range(start, E):
                nb = Bl + [e]
                if np.all(self.R(nb, ones) <= self.hi):
                    rec(nb, e + 1)

        rec([], 0)
        return out

    def _ev(self, brk, e):
        bs = set(brk)
        free = np.array([m for m in range(self.E) if m not in bs])
        memo = {}

        def full(x):
            s = np.ones(self.E)
            s[free] = x
            return s

        def ev(x):
            k = x.tobytes()
            if k in memo:
                return memo[k]
            Li, R, dVk, dvf = self.solve(self.g(brk, full(x)))
            c = self.g0[e] / self.A_mm2
            w = self.B @ (Li @ self.B[e])
            sg = np.sign(dvf[e]) or 1.0
            dJ = -sg * c * w * dvf * self.g0
            dR = -(dVk ** 2) * self.g0[:, None]
            memo.clear()
            memo[k] = (c * abs(dvf[e]), dJ[free], R, dR[free])
            return memo[k]

        return ev, free, full

    def feas(self, brk, x0):
        ev, free, full = self._ev(brk, 0)
        lo, hi, Rm = self.Rm * (1 - 0.9 * self.tol), self.Rm * (1 + 0.9 * self.tol), self.Rm

        def f(x):
            _, _, R, dR = ev(x)
            a = np.maximum(R - hi, 0) / Rm
            b = np.maximum(lo - R, 0) / Rm
            return (a @ a + b @ b) * 1e6, (dR @ (2 * a / Rm) - dR @ (2 * b / Rm)) * 1e6

        r = minimize(f, x0, jac=True, bounds=[(self.smin, self.smax)] * len(free), method="L-BFGS-B",
                     options=dict(maxiter=500, ftol=1e-16, gtol=1e-14))
        return full(r.x) if r.fun < 1e-8 else None

    def push(self, brk, e, s0):
        ev, free, full = self._ev(brk, e)
        Rm, lo, hi = self.Rm, self.lo, self.hi
        cons = [{"type": "ineq", "fun": lambda x: (hi - ev(x)[2]) / Rm, "jac": lambda x: -ev(x)[3].T / Rm[:, None]},
                {"type": "ineq", "fun": lambda x: (ev(x)[2] - lo) / Rm, "jac": lambda x: ev(x)[3].T / Rm[:, None]}]
        r = minimize(lambda x: -ev(x)[0], s0[free], jac=lambda x: -ev(x)[1],
                     bounds=[(self.smin, self.smax)] * len(free), constraints=cons, method="SLSQP",
                     options=dict(maxiter=300, ftol=1e-14))
        s = full(np.clip(r.x, self.smin, self.smax))
        if self.check(brk, s):
            return float(self.J(brk, s)[e]), s
        for a in (0.5, 0.25, 0.1, 0.0):
            s2 = a * s + (1 - a) * s0
            if self.check(brk, s2):
                return float(self.J(brk, s2)[e]), s2
        return 0.0, s0


def reference(c):
    C = Case(c)
    E = C.E
    t0 = time.time()
    sets = C.dfs_sets()
    ones = np.ones(E)
    R1 = np.array([C.R(b, ones) for b in sets])
    J1 = np.array([C.J(b, ones) for b in sets])
    nec = np.all(R1 >= C.lo * C.smin, 1) & np.all(R1 <= C.hi, 1)
    rng = np.random.default_rng(0)
    F = {}
    for i in np.where(nec)[0]:
        b = sets[i]
        nf = E - len(b)
        for x0 in (np.ones(nf), rng.uniform(C.smin, 1, nf)):
            s = C.feas(b, x0)
            if s is not None:
                F[int(i)] = s
                break
    fi = np.array(sorted(F))
    rows = []
    for e in range(E):
        order = fi[np.argsort(-J1[fi, e])]
        best = (0.0, None, None, None)
        npush = 0
        for rank, i in enumerate(order):
            b = sets[i]
            if e in b:
                continue
            J, s = C.push(b, e, F[i])
            npush += 1
            if J > best[0]:
                best = (J, list(b), s.tolist(), rank)
        ow = None
        for i in fi:
            if e in sets[i]:
                ow = {"open_branches": [int(x) for x in sets[i]], "area_fraction": [float(x) for x in F[int(i)]]}
                break
        rows.append({"branch": e, "J_sup_A_per_mm2": best[0] * C.scale,
                     "witness": {"open_branches": [int(x) for x in best[1]], "area_fraction": best[2]},
                     "open_witness": ow, "n_feasible_open": int(sum(e in sets[i] for i in fi)),
                     "rank": best[3], "pushes": npush})
        print(e, "%.3f rank %s pushes %d" % (rows[-1]["J_sup_A_per_mm2"], best[3], npush), flush=True)
    return {"n_open_sets_listed": len(sets), "n_necessary": int(nec.sum()), "n_feasible_sets": len(fi),
            "seconds": round(time.time() - t0, 1), "branches": rows}


def main():
    grids = json.load(open(sys.argv[1], encoding="utf-8"))
    out = {"grids": {}}
    for name in grids:
        print("grid", name, flush=True)
        out["grids"][name] = reference(grids[name])
    with open(sys.argv[2], "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    main()
