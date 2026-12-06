#!/usr/bin/env python3
"""Reference solution: tie synchronising coefficients from a probing test, and RoCoF bounds.

Model. Area i has inertia M_i and frequency deviation f_i = (1/2pi) d(delta_i)/dt. With L(K) the
weighted Laplacian of the ties and alpha the damping per unit inertia,
    M delta'' + alpha M delta' + L(K) delta = P(t).
Mass-normalised modes phi_r (M^-1/2 L M^-1/2 has eigenvalues lam_r, lam_0 = 0) give the probing
transfer function from area a to the PMU at area b
    G(s) = 1e3 (s / 2pi) sum_r rho_r / (s^2 + alpha s + lam_r),   rho_r = phi_r(a) phi_r(b),
with rho_0 = 1 / sum(M) and sum_r rho_r = 0 (a != b).

Method, per system:
 1. Rational fit. With u = s^2 + alpha s, y = 2pi G / (1e3 s) - rho_0 / u = sum_{r>=1} rho_r/(u + lam_r).
    Real poles are found by vector fitting in u (weighted by the error bound), then lam and rho are
    refined by Levenberg-Marquardt on the normalised complex errors with sum rho = 0 imposed.
 2. Census. The fitted modal data (9 eigenvalues, 9 products, one fixed by the sum) are matched by
    the 17 log-coefficients with a batched Levenberg-Marquardt, in cycles of 60 000 random
    log-uniform starts (a quarter over the range of the true coefficients, three quarters over the
    stated range) followed by expansion from perturbed starts (normal steps of 0.5 and 1.0 in log K,
    200 per solution and spread) around every new solution, until a cycle adds nothing (at least
    four cycles) or the time share of the system runs out. Solutions with small random-start basins
    usually lie close to others in log K, so the expansion reaches them; the isolated ones are
    reached more often from the stated range than from the narrower range of the true values.
 3. Each solution inside the stated range is moved, if needed, to the interior of the error discs by
    minimax LP steps on the raw data; those that reach it are members of the feasible set S. (With a
    weakly observed mode the fitted modal data can be matched only to about 1e-5 near some parts; the
    raw-data step decides membership.)
 4. Peak RoCoF from the modal step response; for every area the twins with the largest (smallest)
    peaks are pushed further inside their part of S by sequential LP over log K (error discs
    replaced by inscribed polygons, exact check after every step). The best value is the bound and
    its coefficients the witness.
"""
import json
import math
import sys
import time

import numpy as np
from scipy.optimize import linprog

K_LO, K_HI = 40.0, 40000.0
K_TRUE_LO, K_TRUE_HI = 400.0, 4000.0
ERR_REL, ERR_ABS = 0.003, 2e-5
MARGIN = 0.9995
TOTAL_BUDGET = 6300.0          # seconds for all systems together (stated limit 7200 s)


# ------------------------------------------------------------------ physics
class System:
    def __init__(self, rec):
        self.n = int(rec["area_count"])
        self.M = np.array(rec["inertia_mws2_per_rad"], float)
        self.ties = [(int(t["from_area"]), int(t["to_area"])) for t in rec["ties"]]
        self.E = len(self.ties)
        self.alpha = float(rec["damping_per_inertia_per_s"])
        p = rec["probing"]
        self.a, self.b = int(p["injection_area"]), int(p["pmu_area"])
        self.F = np.array(p["frequency_hz"], float)
        self.G = np.array([complex(x, y) for x, y in p["response_mhz_per_mw"]])
        tr = rec["trip"]
        self.c, self.dP = int(tr["area"]), float(tr["power_mw"])
        self.tw = float(tr["rocof_window_s"])
        self.times = np.array(tr["report_time_s"], float)
        self.s = 2j * np.pi * self.F
        self.tau = ERR_REL * np.abs(self.G) + ERR_ABS
        inc = np.zeros((self.E, self.n))
        for e, (i, j) in enumerate(self.ties):
            inc[e, i], inc[e, j] = 1.0, -1.0
        self.inc = inc

    def lap(self, K):
        return (self.inc.T * K) @ self.inc

    def modes(self, K):
        w = 1.0 / np.sqrt(self.M)
        lam, U = np.linalg.eigh(self.lap(K) * np.outer(w, w))
        lam[0] = 0.0
        return lam, U * w[:, None]

    def response(self, K):
        lam, Phi = self.modes(K)
        rho = Phi[self.a] * Phi[self.b]
        u = self.s ** 2 + self.alpha * self.s
        return 1e3 * self.s / (2 * np.pi) * (rho[None, :] / (u[:, None] + lam[None, :])).sum(1)

    def errors(self, K):
        return np.abs(self.G - self.response(K)) / self.tau

    def response_jac(self, K):
        """dG/dlogK by nodal solves at every probing frequency."""
        Lp = self.lap(K)
        Ms = np.diag(self.M)
        u = self.s ** 2 + self.alpha * self.s
        Y = u[:, None, None] * Ms[None] + Lp[None]
        X = np.linalg.inv(Y)                        # (F,n,n), symmetric
        xa, xb = X[:, :, self.a], X[:, :, self.b]
        Ga = 1e3 * self.s / (2 * np.pi) * xa[:, self.b]
        da = xa @ self.inc.T                         # (F,E)
        db = xb @ self.inc.T
        J = -(1e3 * self.s / (2 * np.pi))[:, None] * da * db * K[None, :]
        return Ga, J

    def rocof(self, K):
        lam, Phi = self.modes(K)
        t1 = self.times
        t0 = self.times - self.tw

        def fdev(t):
            t = np.maximum(t, 0.0)
            q = np.zeros((self.n, len(t)))
            q[0] = -self.dP * Phi[self.c, 0] * (1 - np.exp(-self.alpha * t)) / self.alpha
            for r in range(1, self.n):
                wd = math.sqrt(lam[r] - self.alpha ** 2 / 4)
                q[r] = -self.dP * Phi[self.c, r] * np.exp(-self.alpha * t / 2) * np.sin(wd * t) / wd
            return (Phi @ q) / (2 * np.pi)
        R = (fdev(t1) - fdev(t0)) / self.tw
        return np.abs(R).max(1)


# ------------------------------------------------------------------ step 1: rational fit
def fit_modal(sy):
    n = sy.n
    nm = n - 1
    rho0 = 1.0 / sy.M.sum()
    u = sy.s ** 2 + sy.alpha * sy.s
    scale = 2 * np.pi / (1e3 * sy.s)
    y = sy.G * scale - rho0 / u
    w = 1.0 / (sy.tau * np.abs(scale))
    lam = np.geomspace((2 * np.pi * 0.07) ** 2, (2 * np.pi * 2.3) ** 2, nm)
    for _ in range(40):
        Phi = 1.0 / (u[:, None] + lam[None, :])
        A = np.hstack([Phi, -(y[:, None] * Phi)]) * w[:, None]
        rhs = y * w
        Ar = np.vstack([A.real, A.imag])
        br = np.concatenate([rhs.real, rhs.imag])
        x = np.linalg.lstsq(Ar, br, rcond=None)[0]
        ct = x[nm:]
        # zeros of sigma(u) = 1 + sum ct/(u + lam): eigenvalues of diag(-lam) - 1 ct^T
        new = -np.linalg.eigvals(np.diag(-lam) - np.outer(np.ones(nm), ct))
        new = np.abs(new.real)
        new = np.clip(np.sort(new), (2 * np.pi * 0.02) ** 2, (2 * np.pi * 4.0) ** 2)
        if np.max(np.abs(new - lam) / lam) < 1e-10:
            lam = new
            break
        lam = new
    Phi = 1.0 / (u[:, None] + lam[None, :])
    A = Phi * w[:, None]
    rho = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([(y * w).real, (y * w).imag]), rcond=None)[0]

    # LM refine on the normalised errors with sum(rho) = -rho0 (rho_last eliminated)
    def unpack(p):
        lm = np.exp(p[:nm])
        rh = np.concatenate([p[nm:], [-rho0 - p[nm:].sum()]])
        return lm, rh

    def resid(p):
        lm, rh = unpack(p)
        g = 1e3 * sy.s / (2 * np.pi) * (rho0 / u + (rh[None, :] / (u[:, None] + lm[None, :])).sum(1))
        d = (g - sy.G) / sy.tau
        return np.concatenate([d.real, d.imag])
    p = np.concatenate([np.log(lam), rho[:-1]])
    mu = 1e-3
    r = resid(p)
    f = r @ r
    for _ in range(200):
        J = np.empty((len(r), len(p)))
        for k in range(len(p)):
            h = 1e-7 * max(1.0, abs(p[k])) if k < nm else 1e-7 * max(abs(p[k]), 1e-6)
            q = p.copy()
            q[k] += h
            J[:, k] = (resid(q) - r) / h
        H = J.T @ J
        g = J.T @ r
        improved = False
        for _ in range(12):
            step = -np.linalg.solve(H + mu * np.diag(np.diag(H) + 1e-30), g)
            q = p + step
            rq = resid(q)
            fq = rq @ rq
            if fq < f:
                p, r, f, improved = q, rq, fq, True
                mu = max(mu / 5, 1e-12)
                break
            mu *= 10
        if not improved or np.max(np.abs(step)) < 1e-12:
            break
    lam, rho = unpack(p)
    order = np.argsort(lam)
    return lam[order], rho[order]


# ------------------------------------------------------------------ step 2: census
class Matcher:
    """Batched LM over z = log(K / 1000) matching (lam_1.., u_r(a) u_r(b)) of the
    orthonormal eigen-decomposition of M^-1/2 L M^-1/2 (M in units of 100 MW s^2/rad)."""

    def __init__(self, sy, lam, rho):
        self.sy = sy
        self.n = sy.n
        self.mm = sy.M / 100.0
        self.Wm = sy.inc / np.sqrt(self.mm)[None, :]
        self.WmT = self.Wm.T.copy()
        # orthonormal products u_r(a) u_r(b) = rho_r sqrt(M_a M_b); eigenvalues in units of 10 rad^2/s^2
        self.tl = lam / 10.0
        self.tp = rho * math.sqrt(sy.M[sy.a] * sy.M[sy.b])

    def rj(self, z):
        n, a, b = self.n, self.sy.a, self.sy.b
        g = np.exp(z)
        lam, U = np.linalg.eigh(np.matmul(self.WmT[None] * g[:, None, :], self.Wm[None]))
        Bm = np.matmul(self.Wm[None], U)                       # (B,E,n)
        D = lam[:, :, None] - lam[:, None, :]
        ii = np.arange(n)
        D[:, ii, ii] = np.inf
        CinvT = np.transpose(1.0 / D, (0, 2, 1))
        pa, pb = U[:, a, :], U[:, b, :]
        da = np.matmul(Bm * pa[:, None, :], CinvT) * Bm
        db = np.matmul(Bm * pb[:, None, :], CinvT) * Bm
        r1 = (lam[:, 1:] - self.tl) / self.tl
        r2 = 10.0 * (pa[:, 1:] * pb[:, 1:] - self.tp)
        J1 = (Bm[:, :, 1:] ** 2) / self.tl
        J2 = 10.0 * (da * pb[:, None, :] + pa[:, None, :] * db)[:, :, 1:]
        r = np.concatenate([r1, r2], 1)
        J = np.concatenate([J1, J2], 2).transpose(0, 2, 1) * g[:, None, :]
        return r, J

    def run(self, z, iters=500):
        B, E = z.shape
        mu = np.full(B, 1e-2)
        r, J = self.rj(z)
        f = (r * r).sum(1)
        alive = np.isfinite(f)
        f[~alive] = np.inf
        eye = np.eye(E)[None]
        for it in range(iters):
            if it == 120:
                alive &= f < 4e-4
            elif it == 300:
                alive &= f < 2.5e-5
            idx = np.where(alive & (f > 1e-20))[0]
            if idx.size == 0:
                break
            Ji, ri = J[idx], r[idx]
            JiT = np.transpose(Ji, (0, 2, 1))
            H = np.matmul(JiT, Ji)
            gr = np.matmul(JiT, ri[:, :, None])[:, :, 0]
            dg = np.einsum('bii->bi', H)
            Hd = H + (mu[idx][:, None] * (dg + 1e-9))[:, :, None] * eye
            try:
                st = -np.linalg.solve(Hd, gr[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError:
                st = np.zeros_like(gr)
                for q in range(idx.size):
                    st[q] = -np.linalg.lstsq(Hd[q], gr[q], rcond=None)[0]
            zn = np.clip(z[idx] + np.clip(st, -1, 1), -8, 8)
            rn, Jn = self.rj(zn)
            fn = (rn * rn).sum(1)
            ok = np.isfinite(fn) & (fn < f[idx])
            gi = idx[ok]
            z[gi], r[gi], J[gi], f[gi] = zn[ok], rn[ok], Jn[ok], fn[ok]
            mu[gi] = np.maximum(mu[gi] / 4, 1e-12)
            bi = idx[~ok]
            mu[bi] *= 8
            alive[bi[mu[bi] > 1e8]] = False
        return z, np.sqrt(f)


def _absorb(mt, z0, sols, batch=1000):
    """Run the matcher from the starts z0 and add every new solution with a scaled modal residual below
    1e-4 to sols (membership in S is decided later on the raw data); returns the count added."""
    added = 0
    for k in range(0, len(z0), batch):
        z, res = mt.run(z0[k:k + batch].copy())
        for q in np.where(res < 1e-4)[0]:
            if not any(np.max(np.abs(s - z[q])) < 1e-3 for s in sols):
                sols.append(z[q].copy())
                added += 1
    return added


def census(sy, lam, rho, deadline, rng, random_round=60000, per_solution=200, spreads=(0.5, 1.0)):
    """Cycles of (a) random starts, a quarter log-uniform over the range of the true coefficients and
    three quarters over the stated range, and (b) expansion: for each spread, perturbed starts
    (normal in log K) around every solution not yet expanded with it, repeated until no new solution
    appears. Stops after a cycle that adds nothing once four cycles are done, or at the deadline."""
    mt = Matcher(sy, lam, rho)
    true_range = (math.log(K_TRUE_LO / 1000.0), math.log(K_TRUE_HI / 1000.0))
    stated_range = (math.log(K_LO / 1000.0), math.log(K_HI / 1000.0))
    sols = []
    expanded = {sp: 0 for sp in spreads}
    cycle = 0
    while time.time() < deadline:
        added = _absorb(mt, rng.uniform(*true_range, (random_round // 4, sy.E)), sols)
        added += _absorb(mt, rng.uniform(*stated_range, (random_round - random_round // 4, sy.E)), sols)
        for sp in spreads:
            while expanded[sp] < len(sols) and time.time() < deadline:
                fresh = sols[expanded[sp]:]
                expanded[sp] = len(sols)
                starts = np.concatenate([s[None] + rng.normal(0.0, sp, (per_solution, sy.E)) for s in fresh])
                added += _absorb(mt, starts, sols)
        cycle += 1
        log(f"  census cycle {cycle}: {len(sols)} solutions ({added} new)")
        if cycle >= 4 and added == 0:
            break
    return [np.exp(s) * 1000.0 for s in sols]


# ------------------------------------------------------------------ steps 3-4: feasibility and pushes
POLY = 32
TH = np.linspace(0, 2 * np.pi, POLY, endpoint=False)
COS_IN = math.cos(math.pi / POLY)


TH8 = np.linspace(0, 2 * np.pi, 8, endpoint=False)
COS8 = math.cos(math.pi / 8)


def lin_constraints(sy, K, with_scale=False):
    """Linearised error discs: a 32-sided inscribed polygon where the error exceeds 0.6 of the
    bound, an 8-sided one elsewhere (room enough for the small steps taken)."""
    G, J = sy.response_jac(K)
    res = G - sy.G
    near = np.abs(res) > 0.6 * sy.tau
    rows, rhs, scale = [], [], []
    for th, cs, sel in ((TH, COS_IN, near), (TH8, COS8, ~near)):
        if not sel.any():
            continue
        Jr, Ji, rr, ri, tt = J.real[sel], J.imag[sel], res.real[sel], res.imag[sel], sy.tau[sel]
        rows.append((np.cos(th)[:, None, None] * Jr[None] + np.sin(th)[:, None, None] * Ji[None]).reshape(-1, sy.E))
        rhs.append((MARGIN * tt[None, :] * cs - (np.cos(th)[:, None] * rr[None] + np.sin(th)[:, None] * ri[None])).reshape(-1))
        scale.append(np.repeat((tt * cs)[None, :], len(th), 0).reshape(-1))
    A, b = np.vstack(rows), np.concatenate(rhs)
    return (A, b, np.concatenate(scale)) if with_scale else (A, b)


def make_feasible(sy, K, rounds=40):
    """Minimax steps on the largest normalised error: LP over log K with the discs linearised, each
    step taken at the fraction (1, 1/2, ..., 1/32) that lowers the exact largest error most; the trust
    box shrinks when no fraction helps."""
    err = sy.errors(K).max()
    tr = 0.02
    for _ in range(rounds):
        if err <= MARGIN:
            return K
        A, b, sc = lin_constraints(sy, K, with_scale=True)
        Ab = np.hstack([A, -sc[:, None]])
        c = np.zeros(sy.E + 1)
        c[-1] = 1.0
        lp = linprog(c, A_ub=Ab, b_ub=b, bounds=[(-tr, tr)] * sy.E + [(None, None)], method="highs")
        if lp.status != 0:
            return None
        best_K, best_e = None, err
        for frac in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125):
            Kn = K * np.exp(frac * lp.x[:sy.E])
            if np.any(Kn <= K_LO) or np.any(Kn >= K_HI):
                continue
            e = sy.errors(Kn).max()
            if e < best_e:
                best_K, best_e = Kn, e
        if best_K is None:
            tr /= 4
            if tr < 1e-6:
                return None
            continue
        K, err = best_K, best_e
    return K if err <= MARGIN else None


def peak_grad(sy, K, base):
    z = np.log(K)
    h = 1e-6
    return np.array([(sy.rocof(np.exp(z + h * e)) - base) / h for e in np.eye(sy.E)])   # (E, n)


def push(sy, K, area, sign, rounds=8):
    best_K = K.copy()
    best = sign * sy.rocof(K)[area]
    z = np.log(K)
    for _ in range(rounds):
        Kc = np.exp(z)
        base = sy.rocof(Kc)
        gr = peak_grad(sy, Kc, base)[:, area] * sign
        A, b = lin_constraints(sy, Kc)
        moved = False
        for tr in (0.05, 0.0125, 0.003):
            lp = linprog(-gr, A_ub=A, b_ub=b, bounds=[(-tr, tr)] * sy.E, method="highs")
            if lp.status != 0:
                continue
            for frac in (1.0, 0.5, 0.25, 0.125):
                Kn = np.exp(z + frac * lp.x)
                if np.any(Kn <= K_LO) or np.any(Kn >= K_HI) or sy.errors(Kn).max() > MARGIN:
                    continue
                v = sign * sy.rocof(Kn)[area]
                if v > best + 1e-12:
                    best, best_K, z, moved = v, Kn, np.log(Kn), True
                break
            if moved:
                break
        if not moved:
            break
    return best_K, sign * best


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def solve_system(sy, census_deadline, rng):
    lam, rho = fit_modal(sy)
    log(f" modal fit: modes {np.round(np.sqrt(lam) / (2 * np.pi), 4)}")
    twins = census(sy, lam, rho, census_deadline, rng)
    feas = []
    for K in twins:
        if np.any(K <= K_LO * 1.0001) or np.any(K >= K_HI / 1.0001):
            continue
        Kf = make_feasible(sy, K)
        if Kf is not None:
            feas.append(Kf)
    if not feas:
        raise RuntimeError("no feasible twin")
    log(f" {len(feas)} feasible twins")
    errs = [np.sqrt(np.mean(sy.errors(K) ** 2)) for K in feas]
    point = feas[int(np.argmin(errs))]
    P = np.array([sy.rocof(K) for K in feas])
    bounds = {}
    for i in range(sy.n):
        entry = {}
        for side, sign in (("lower", -1), ("upper", 1)):
            vals = sign * P[:, i]
            top = vals.max()
            cand = np.where(vals >= top - 0.03 * abs(top))[0]
            cand = cand[np.argsort(-vals[cand])][:3]
            best_v, best_K = None, None
            for q in cand:
                Kp, v = push(sy, feas[q], i, sign)
                if best_v is None or sign * v > sign * best_v:
                    best_v, best_K = v, Kp
            entry[side] = (best_v, best_K)
        bounds[str(i)] = entry
    return point, bounds


def main():
    t0 = time.time()
    inp, outp = sys.argv[1], sys.argv[2]
    with open(inp, "r", encoding="utf-8") as fh:
        systems = json.load(fh)["systems"]
    names = list(systems)
    rng = np.random.default_rng(20261112)
    out = {}
    for k, name in enumerate(names):
        sy = System(systems[name])
        share = (TOTAL_BUDGET - (time.time() - t0)) / (len(names) - k)
        log(f"{name}: time share {share:.0f} s")
        point, bounds = solve_system(sy, time.time() + 0.7 * share, rng)
        out[name] = {
            "synchronizing_coefficient_mw_per_rad": [float(v) for v in point],
            "rocof_peak_hz_per_s": [float(v) for v in sy.rocof(point)],
            "certified_bounds": {
                key: {side: {"value": float(sy.rocof(Kw)[int(key)]),
                             "synchronizing_coefficient_mw_per_rad": [float(v) for v in Kw]}
                      for side, (_, Kw) in entry.items()}
                for key, entry in bounds.items()},
        }
    with open(outp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    log(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
