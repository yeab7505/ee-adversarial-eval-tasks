#!/usr/bin/env python3
"""Reference probabilities and minimum-norm failure points for the SRAM column cases.

Independent of solution/solve.py (nothing is imported or seeded from it).  Differences from the oracle at every
stage:

* Bitline D: the ODE C dV_D/dt = -I_cell(V_D) - S_same h(V_D) is integrated in time with DOP853 (rtol 1e-10) for a
  whole batch of (ax0, pd0, S_same) nodes at once, with V_Q from a damped Newton iteration (the oracle uses a
  quadrature of dt/dV and bisection).
* Bitline R: V_R(t) from DOP853 on a dense S_opp t grid (the oracle inverts a cumulative trapezoid of 1/h).
* Leakage sums: the law of a sum of m iid factors exp(-a z) is split by the number K of factors with z < -5.5.
  K = 0, 1, 2 are kept (P(K >= 3) < 1e-15 for every case), the remaining "bulk" sum of factors with z >= -5.5 is
  convolved by FFT on a uniform linear grid, and the K factors below -5.5 are integrated by Gauss-Legendre
  quadrature (the oracle doubles a log-domain grid).
* Outer integrals: Gauss-Legendre panels in (ax0, pd0); monotone cubic (PCHIP) interpolation in log S_same
  between nodes at normal-score-spaced quantiles of S_same.
* Read upset: integrates over (pu1, pd1) outside and solves for the pd0 boundary value inside (the oracle solves for
  pd1 inside).
* Design points: minimum of |z|^2 over the failure set, enumerated over k = 0..6 opposite-data cells taking one
  value and the others a second value (the Lagrange condition z exp(a z) = const allows at most two distinct
  values), with SLSQP on the explicit margin constraint and several starts per k.

Writes tests/verification/reference_bounds.json.
"""
import json
import math
import os
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import minimize
from scipy.special import ndtr, ndtri

KB = 1.380649e-23
QE = 1.602176634e-19
ZCUT = 5.5


def ekv(vgs, vds, vth, beta, n, vt):
    a = (vgs - vth) / (2.0 * n * vt)
    b = (vgs - vth - n * vds) / (2.0 * n * vt)
    return 2.0 * n * beta * vt * vt * (np.logaddexp(0.0, a) ** 2 - np.logaddexp(0.0, b) ** 2)


class Ref:
    def __init__(self, c):
        self.c = c
        self.VDD = c["supply_voltage_V"]
        self.vt = KB * c["temperature_K"] / QE
        self.n = c["slope_factor"]
        self.eta = c["dibl_coefficient"]
        self.vn = c["nmos_vth0_V"]
        self.vp = c["pmos_vth0_V"]
        self.b = c["beta_A_per_V2"]
        self.s = c["sigma_vth_V"]
        self.C = c["bitline_capacitance_F"]
        bits = np.asarray(c["stored_bits"])
        i = c["selected_cell"]
        self.N = len(bits)
        oth = np.array([j for j in range(self.N) if j != i])
        self.same_mask = bits[oth] == bits[i]
        self.Ns = int(self.same_mask.sum())
        self.No = self.N - 1 - self.Ns
        self.sD = 1.0 if bits[i] == 0 else -1.0
        sa = c["sense_amplifier"]
        self.cm = np.asarray(sa["coefficients"], float)
        self.sm = np.asarray(sa["sigma_vth_V"], float)
        self.so = float(np.linalg.norm(self.cm * self.sm))
        self.Vres = c["resolution_margin_V"]
        self.ts = list(c.get("sense_times_ns", []))
        self.a = self.s["access"] / (self.n * self.vt)
        self.IS = 2 * self.n * self.b["access"] * self.vt ** 2

    # devices
    def i_ax(self, vd, vq, za):
        return ekv(self.VDD - vq, vd - vq, self.vn + self.s["access"] * za - self.eta * (vd - vq), self.b["access"], self.n, self.vt)

    def i_pd(self, vq, zp):
        return ekv(self.VDD, vq, self.vn + self.s["pull_down"] * zp - self.eta * vq, self.b["pull_down"], self.n, self.vt)

    def vq(self, vd, za, zp, iters=80, x0=None):
        """Safeguarded Newton on f(x) = I_ax - I_pd (decreasing in x) inside the bracket [0, vd], iterated on the
        unconverged elements until each has converged to 1e-12 V + 1e-9 relative."""
        b = np.broadcast_arrays(np.asarray(vd, float), np.asarray(za, float), np.asarray(zp, float))
        shape = b[0].shape
        vd, za, zp = (np.array(a).ravel() for a in b)
        lo = np.zeros(vd.shape)
        hi = vd.copy()
        x = 0.15 * vd if x0 is None else np.clip(np.ravel(x0), 1e-9, vd * (1 - 1e-9))
        act = np.arange(len(vd))
        for _ in range(iters):
            v, a_, p_, xx = vd[act], za[act], zp[act], x[act]
            f = self.i_ax(v, xx, a_) - self.i_pd(xx, p_)
            lo[act] = np.where(f > 0, xx, lo[act])
            hi[act] = np.where(f > 0, hi[act], xx)
            e = 1e-7
            df = (self.i_ax(v, xx + e, a_) - self.i_pd(xx + e, p_) - f) / e
            xn = xx - f / np.where(df < 0, df, -1e-12)
            bad = (xn <= lo[act]) | (xn >= hi[act]) | ~np.isfinite(xn)
            xn = np.where(bad, 0.5 * (lo[act] + hi[act]), xn)
            conv = np.abs(xn - xx) <= 1e-12 + 1e-9 * np.abs(xx)
            x[act] = xn
            act = act[~conv]
            if act.size == 0:
                break
        return x.reshape(shape)

    def icell(self, vd, za, zp):
        x = self.vq(vd, za, zp)
        return self.i_pd(x, zp)

    def h(self, V):
        return self.IS * np.exp((-self.vn + self.eta * V) / (self.n * self.vt)) * (1 - np.exp(-V / self.vt))

    def vm(self, zu, zd):
        zu, zd = np.broadcast_arrays(np.asarray(zu, float), np.asarray(zd, float))
        lo = np.zeros(zu.shape)
        hi = np.full(zu.shape, self.VDD)
        for _ in range(64):
            v = 0.5 * (lo + hi)
            ip = ekv(self.VDD - v, self.VDD - v, self.vp + self.s["pull_up"] * zu - self.eta * (self.VDD - v), self.b["pull_up"], self.n, self.vt)
            idn = ekv(v, v, self.vn + self.s["pull_down"] * zd - self.eta * v, self.b["pull_down"], self.n, self.vt)
            lo = np.where(idn < ip, v, lo)
            hi = np.where(idn < ip, hi, v)
        return 0.5 * (lo + hi)

    # bitlines by DOP853
    def vd_batch(self, za, zp, Ss, ts_ns):
        za, zp, Ss = (np.ravel(x).astype(float) for x in np.broadcast_arrays(za, zp, Ss))
        warm = {"x": self.vq(np.full(za.shape, self.VDD), za, zp)}
        def rhs(t, V):
            # States that fall below 0.25 VDD are frozen smoothly: they are more than 0.5 V below line R and
            # can never be in the failure set, and freezing them keeps the batch step size set by the
            # states that matter.
            V = np.clip(V, 1e-6, self.VDD)
            x = self.vq(V, za, zp, x0=warm["x"])
            warm["x"] = x
            gate = 0.5 * (1.0 + np.tanh((V - 0.25 * self.VDD) / 0.03))
            return -gate * (self.i_pd(x, zp) + Ss * self.h(V)) / self.C
        sol = solve_ivp(rhs, (0, max(ts_ns) * 1e-9), np.full(za.shape, self.VDD), method="DOP853",
                        t_eval=np.asarray(ts_ns) * 1e-9, rtol=1e-10, atol=1e-12)
        return sol.y  # (M, len(ts))

    def VR(self, S, t):
        x = np.asarray(S) * t / self.C
        V = np.empty(np.shape(x))
        flat = np.ravel(x)
        xs = np.unique(np.concatenate([[0.0], flat]))
        sol = solve_ivp(lambda u, V: -self.h(V), (0, xs[-1] if xs[-1] > 0 else 1e-30), [self.VDD], method="DOP853",
                        rtol=1e-12, atol=1e-15, t_eval=xs)
        return np.interp(flat, xs, sol.y[0]).reshape(np.shape(x))


# ---- leakage-sum law: bulk FFT + explicit outliers ----
def bulk_and_outliers(m, a, ds=None):
    """Returns list of (prob_K, sampler) as discrete laws (values, weights) of S for K = 0, 1, 2."""
    pc = float(ndtr(-ZCUT))
    smax_one = math.exp(a * ZCUT)
    mean_one = math.exp(a * a / 2)
    if ds is None:
        ds = 0.02
    L = int(2 ** math.ceil(math.log2((m * mean_one * 3.0 + 40 * math.sqrt(m) * mean_one * 4 + 2.5 * smax_one) / ds)))
    s = np.arange(L) * ds
    # single truncated factor: z >= -ZCUT  <=>  s <= smax_one; P(s <= x) = P(z >= -log(x)/a)
    edges = np.concatenate([[0.0], (np.arange(L) + 0.5) * ds])
    with np.errstate(divide="ignore"):
        cdf = ndtr(np.where(edges > 0, np.log(np.maximum(edges, 1e-300)) / a, -np.inf))
    cdf = np.minimum(cdf, 1 - pc)
    w1 = np.diff(cdf) / (1 - pc)
    f1 = np.fft.rfft(w1)

    def bulk(k):
        if k == 0:
            return np.array([0.0]), np.array([1.0])
        with np.errstate(divide="ignore", invalid="ignore"):
            fk = np.exp(k * np.log(f1.astype(complex)))
        w = np.fft.irfft(fk, n=L)
        w = np.maximum(w, 0.0)
        w /= w.sum()
        return s, w

    # outlier factor values: z in (-12, -ZCUT), Gauss-Legendre in z
    xg, wg = leggauss(160)
    zlo, zhi = -12.0, -ZCUT
    zq = 0.5 * (zhi - zlo) * xg + 0.5 * (zhi + zlo)
    wq = 0.5 * (zhi - zlo) * wg * np.exp(-0.5 * zq ** 2) / math.sqrt(2 * math.pi) / pc
    sq = np.exp(-a * zq)
    laws = []
    for K in range(0, 3):
        if K > m:
            break
        pK = math.comb(m, K) * pc ** K * (1 - pc) ** (m - K)
        bv, bw = bulk(m - K)
        if m - K > 0:
            bv, bw = compress_log(bv, bw)
        if K == 0:
            vals, wts = bv, bw
        elif K == 1:
            vals = (bv[None, :] + sq[:, None]).ravel()
            wts = (bw[None, :] * wq[:, None]).ravel()
        else:
            # two outliers: tensor quadrature on a coarser rule
            x2, w2 = leggauss(60)
            z2 = 0.5 * (zhi - zlo) * x2 + 0.5 * (zhi + zlo)
            w2 = 0.5 * (zhi - zlo) * w2 * np.exp(-0.5 * z2 ** 2) / math.sqrt(2 * math.pi) / pc
            s2 = np.exp(-a * z2)
            pair = (s2[:, None] + s2[None, :]).ravel()
            pw = (w2[:, None] * w2[None, :]).ravel()
            vals = (bv[None, :] + pair[:, None]).ravel()
            wts = (bw[None, :] * pw[:, None]).ravel()
        laws.append((pK, vals, wts))
    return laws


def compress_log(vals, wts, dy=0.002):
    """Bin a discrete law onto a uniform grid in log S (linear mass split)."""
    keep = (wts > 0) & (vals > 0)
    v, w = vals[keep], wts[keep]
    y = np.log(v)
    y0 = y.min() - dy
    pos = (y - y0) / dy
    j = np.floor(pos).astype(np.int64)
    f = pos - j
    L = j.max() + 3
    W = np.bincount(j, w * (1 - f), minlength=L) + np.bincount(j + 1, w * f, minlength=L)
    grid = y0 + dy * np.arange(L)
    k = W > 0
    return np.exp(grid[k]), W[k]


def sum_law(m, a, zmin=None):
    """Discrete law of S = sum of m factors (values, weights).  zmin truncates factors at z >= zmin (mass kept
    unnormalised, so the law has total mass P(all z >= zmin))."""
    if m == 0:
        return np.array([0.0]), np.array([1.0])
    if zmin is not None:
        # all factors restricted to z >= zmin: bulk FFT with the truncated single law
        pc = float(ndtr(zmin))
        ds = 0.02
        smax_one = math.exp(-a * zmin)
        mean_one = math.exp(a * a / 2)
        L = int(2 ** math.ceil(math.log2((m * mean_one * 3.0 + 40 * math.sqrt(m) * mean_one * 4 + 2.5 * smax_one) / ds)))
        s = np.arange(L) * ds
        edges = np.concatenate([[0.0], (np.arange(L) + 0.5) * ds])
        with np.errstate(divide="ignore"):
            cdf = ndtr(np.where(edges > 0, np.log(np.maximum(edges, 1e-300)) / a, -np.inf))
        cdf = np.minimum(cdf, 1 - pc)
        w1 = np.diff(cdf)
        tot = w1.sum()
        fk = np.exp(m * np.log(np.fft.rfft(w1 / tot).astype(complex)))
        w = np.maximum(np.fft.irfft(fk, n=L), 0)
        w = w / w.sum() * tot ** m
        return compress_log(s, w)
    vals, wts = [], []
    for pK, v, w in bulk_and_outliers(m, a):
        vals.append(v)
        wts.append(pK * w)
    return compress_log(np.concatenate(vals), np.concatenate(wts))


def gl_panels(lo, hi, width=1.0, order=10):
    x, w = leggauss(order)
    nodes, wts = [], []
    a = lo
    while a < hi - 1e-12:
        b = min(a + width, hi)
        nodes.append(0.5 * (b - a) * x + 0.5 * (a + b))
        wts.append(0.5 * (b - a) * w)
        a = b
    return np.concatenate(nodes), np.concatenate(wts)


def access_probability(R, zmin_opp=None, order=6, nnodes=41):
    so_v, so_w = sum_law(R.No, R.a, zmin=zmin_opp)
    ss_v, ss_w = sum_law(R.Ns, R.a)
    k = ss_w > 1e-40
    ss_v, ss_w = ss_v[k], ss_w[k]
    # S_same above its 1 - 1e-16 quantile only lowers the failure probability; those values are evaluated at the
    # quantile, which overstates their contribution by at most 1e-16.
    if R.Ns:
        cum = np.cumsum(ss_w[::-1])[::-1]
        smax = ss_v[np.nonzero(cum >= 1e-16)[0][-1]]
        ss_v = np.minimum(ss_v, smax)
    z, wz = gl_panels(-6.5, 9.5, 1.0, order)
    wz = wz * np.exp(-0.5 * z ** 2) / math.sqrt(2 * math.pi)
    ZA, ZP = np.meshgrid(z, z, indexing="ij")
    if R.Ns:
        # nodes placed at normal-score-spaced quantiles of S_same (dense where its mass is), plus both ends
        cdf = np.cumsum(ss_w) / ss_w.sum()
        u = np.linspace(ndtri(1e-30), ndtri(1 - 1e-16), nnodes - 2)
        qv = np.interp(ndtr(u), cdf, np.log(ss_v))
        nodes = np.exp(np.unique(np.concatenate([[np.log(ss_v[0])], qv, [np.log(ss_v[-1])]])))
    else:
        nodes = np.array([0.0])
    VDn = R.vd_batch(ZA[..., None] + 0 * nodes, ZP[..., None] + 0 * nodes, np.broadcast_to(nodes, ZA.shape + (len(nodes),)), R.ts)
    VDn = VDn.reshape(ZA.shape + (len(nodes), len(R.ts)))
    out = []
    for it, t_ns in enumerate(R.ts):
        t = t_ns * 1e-9
        vr = R.VR(so_v, t)
        xg = np.linspace(0.0, R.VDD, 9001)
        G = np.empty(len(xg))
        for k0 in range(0, len(xg), 300):
            G[k0:k0 + 300] = (so_w[None, :] * ndtr(-(vr[None, :] - xg[k0:k0 + 300, None] - R.Vres) / R.so)).sum(1)
        Gs = CubicSpline(xg, G)
        if len(nodes) == 1:
            Gz = Gs(VDn[..., 0, it])
        else:
            spl = PchipInterpolator(np.log(nodes), VDn[..., :, it], axis=-1)
            Gz = np.zeros(ZA.shape)
            for sv, sw in zip(ss_v, ss_w):
                Gz += sw * Gs(spl(np.log(sv)))
        out.append(float(np.einsum("i,j,ij->", wz, wz, Gz)))
    return out


def upset_probability(R):
    z, wz = gl_panels(-9.0, 9.0, 0.5, 8)
    wz = wz * np.exp(-0.5 * z ** 2) / math.sqrt(2 * math.pi)
    ZU, ZD = np.meshgrid(z, z, indexing="ij")
    VM = R.vm(ZU, ZD)
    # V_Q(za, zp) table, increasing in zp
    zp_t = np.linspace(-12, 12, 2401)
    P = 0.0
    for ia, za in enumerate(z):
        vq = R.vq(R.VDD, za, zp_t)
        zstar = np.interp(VM, vq, zp_t, left=-np.inf, right=np.inf)  # V_Q >= V_M  <=>  zp >= zstar
        P += wz[ia] * np.einsum("i,j,ij->", wz, wz, ndtr(-zstar))
    return float(P)


# ---- design points ----
def margin_access(R, za, zp, So, Ss, t_ns):
    v = R.vd_batch(np.array([za]), np.array([zp]), np.array([Ss]), [t_ns])[0, 0]
    return float(R.VR(np.array([So]), t_ns * 1e-9)[0] - v - R.Vres)


def access_design(R, t_ns, kmax=4):
    a, No, Ns, so = R.a, R.No, R.Ns, R.so
    fam = {}
    for k in range(0, min(kmax, No) + 1):
        def parts(x):
            za, zp, u, v, w, y = x
            uu = u if k else 0.0
            So = k * math.exp(-a * uu) + (No - k) * math.exp(-a * v)
            Ss = Ns * math.exp(-a * w)
            return za, zp, uu, v, w, y, So, Ss
        def obj(x):
            za, zp, uu, v, w, y, So, Ss = parts(x)
            return za * za + zp * zp + k * uu * uu + (No - k) * v * v + Ns * w * w + y * y
        def con(x):
            za, zp, uu, v, w, y, So, Ss = parts(x)
            return 1e3 * (y * so - margin_access(R, za, zp, So, Ss, t_ns))
        starts = [[2.0, 0.5, 0.0, 0.0, 0.0, 3.0], [4.0, 0.5, 0.0, -0.02, 0.02, 1.0]] if k == 0 else \
            [[0.8, 0.2, -4.5, 0.0, 0.0, 2.0], [1.0, 0.2, -6.0, 0.0, 0.0, 1.0], [1.5, 0.3, -7.5, 0.0, 0.0, 0.5]]
        best = None
        for x0 in starts:
            try:
                bnds = [(None, None)] * 6
                if k:
                    bnds[2] = (-15.0, -2.5)  # keep the k outliers separated from the others
                r = minimize(obj, np.array(x0), method="SLSQP", constraints=[{"type": "ineq", "fun": con}],
                             bounds=bnds, options=dict(ftol=1e-13, maxiter=300))
            except Exception:
                continue
            if con(r.x) > -1e-6 and (best is None or r.fun < best[0]):
                best = (float(r.fun), r.x.copy())
        # an outlier family counts only if its minimum is interior (not pressed against u = -2.5)
        if best is not None and (k == 0 or best[1][2] < -2.5 - 1e-3):
            fam[k] = (math.sqrt(best[0]), best[1].tolist())
    return fam


def upset_design(R):
    def g(x):
        return float(R.vq(R.VDD, x[0], x[1]) - R.vm(x[2], x[3]))
    best = None
    rng = np.random.default_rng(2024)
    for _ in range(40):
        r = minimize(lambda x: float(x @ x), rng.normal(0, 3, 4), method="SLSQP", jac=lambda x: 2 * x,
                     constraints=[{"type": "ineq", "fun": lambda x: 1e3 * g(x)}], options=dict(ftol=1e-15, maxiter=500))
        if g(r.x) > -1e-8 and (best is None or r.fun < best[0]):
            best = (float(r.fun), r.x.copy())
    return math.sqrt(best[0]), best[1].tolist()


def reference_for_case(c, shares=True):
    R = Ref(c)
    P = access_probability(R)
    Pt = access_probability(R, zmin_opp=-3.5) if shares else [float("nan")] * len(P)
    res = {"read_access": [], "read_upset": None}
    for t, p, pt in zip(R.ts, P, Pt):
        fam = access_design(R, t)
        kbest = min(fam, key=lambda k: fam[k][0])
        bstar = fam[kbest][0]
        no_out = fam[0][0]
        outs = [fam[k][0] for k in fam if k > 0]
        best_out = min(outs) if outs else None
        res["read_access"].append({"sense_time_ns": t, "probability": p, "beta_eq": float(-ndtri(p)),
                                   "beta_star": bstar, "family_k": kbest, "beta_no_outlier": no_out,
                                   "beta_best_outlier": best_out,
                                   "share_outlier_below_m3p5": float(1 - pt / p)})
    pu = upset_probability(R)
    bu, xu = upset_design(R)
    res["read_upset"] = {"probability": pu, "beta_eq": float(-ndtri(pu)), "beta_star": bu, "design_point_selected": xu}
    return res


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ver = os.path.join(here, "..", "verification")
    out = {"cases": {}}
    for fn in ("public.json", "heldout.json"):
        data = json.load(open(os.path.join(ver, fn)))
        for name, c in data["columns"].items():
            print("case", name, flush=True)
            out["cases"][name] = reference_for_case(c)
            print(json.dumps(out["cases"][name], indent=1), flush=True)
    json.dump(out, open(os.path.join(ver, "reference_bounds.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
