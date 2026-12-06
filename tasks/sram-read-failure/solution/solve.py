#!/usr/bin/env python3
"""Read-failure probabilities and design points of an SRAM column under threshold-voltage mismatch.

Model (as stated in the task instruction)
-----------------------------------------
* One bitline pair A/B precharged to VDD at t = 0; the word line of the selected cell i steps to VDD at t = 0.
* Line D carries the 0-node of cell i, line R the other line.  s_D = +1 if D = A (b_i = 0), else -1.
* Every transistor m has dVth_m = sigma_m z_m with independent standard normal z_m.
* On-state current: simplified EKV with DIBL; off-state access leakage of unselected cell j onto its own 0-side
  line is s_j h(V), s_j = exp(-sigma_ax z_j / (n vT)), h(V) = I_S exp((-Vth0 + eta V)/(n vT)) (1 - exp(-V/vT)).
* C dV_D/dt = -I_cell(V_D) - S_same h(V_D);  C dV_R/dt = -S_opp h(V_R).
* Read-access failure at t_s: V_R - V_D < V_res + s_D V_os, V_os = sum c_m sigma_m z_m.
* Read upset: V_Q(V_D = VDD) >= V_M(pu1, pd1).

Method
------
1. Reduction.  The read-access event depends on the unselected cells only through S_same and S_opp, on the sense
   amplifier only through the Gaussian scalar s_D V_os, and on the selected cell only through (ax0, pd0).  The
   offset is integrated in closed form (normal tail).
2. Bitline voltages.  Both bitline ODEs are autonomous and one-dimensional, so the time to fall from VDD to V is a
   quadrature: t(V) = C int_V^VDD dV' / (I(V') + S h(V')).  V_R depends on S_opp only through S_opp t.  The cell
   current at each V' comes from a bisection of the series KCL for V_Q.
3. Distributions of S_same and S_opp.  The law of log of a sum of m iid lognormal terms is computed exactly up to
   discretisation by binary doubling of pairwise convolutions on a uniform grid in the log domain (mass split
   linearly between neighbouring grid nodes), covering every term down to z = -9.5.
4. Probability.  P = E_{za,zp}[ E_{S_same}[ G(V_D(za, zp, S_same)) ] ], where G(x) = E_{S_opp}[ Phi_bar(
   (V_R(S_opp) - x - V_res) / sigma_os) ].  Outer integrals by the trapezoidal rule on a fine z grid.
5. Read upset.  V_M is monotone in (pu1, pd1) and V_Q in (ax0, pd0); P = E_{ax0,pd0}[ P(V_M <= V_Q) ] with the inner
   probability evaluated by solving for the pd1 value on the boundary for each pu1 node.
6. Design points.  The minimum of sum z_k^2 subject to sum exp(-a z_k) = r has at most two distinct values among
   the z_k (Lagrange condition z e^{a z} = const), so the minimum-norm failure point is searched over k = 0..4
   cells of the opposite-data group taking one value and the rest another, the same-data group taking one value,
   the selected (ax0, pd0) free, and the sense-amplifier part in closed form.  The smallest over all k is reported.
   Read upset: multistart SLSQP in four variables.
7. Witnesses are moved 2 microvolts inside the failure set and re-checked with an explicit per-cell RK4 solve.
"""
import json
import math
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr

KB = 1.380649e-23
QE = 1.602176634e-19


def ekv(vgs, vds, vth, beta, n, vt):
    a = (vgs - vth) / (2.0 * n * vt)
    b = (vgs - vth - n * vds) / (2.0 * n * vt)
    return 2.0 * n * beta * vt * vt * (np.logaddexp(0.0, a) ** 2 - np.logaddexp(0.0, b) ** 2)


class Column:
    def __init__(self, c):
        self.VDD = float(c["supply_voltage_V"])
        self.vt = KB * float(c["temperature_K"]) / QE
        self.n = float(c["slope_factor"])
        self.eta = float(c["dibl_coefficient"])
        self.vn = float(c["nmos_vth0_V"])
        self.vp = float(c["pmos_vth0_V"])
        b = c["beta_A_per_V2"]
        self.bax, self.bpd, self.bpu = float(b["access"]), float(b["pull_down"]), float(b["pull_up"])
        s = c["sigma_vth_V"]
        self.sax, self.spd, self.spu = float(s["access"]), float(s["pull_down"]), float(s["pull_up"])
        self.C = float(c["bitline_capacitance_F"])
        self.bits = np.array(c["stored_bits"], dtype=int)
        self.N = len(self.bits)
        self.i = int(c["selected_cell"])
        others = np.array([j for j in range(self.N) if j != self.i], dtype=int)
        self.others = others
        self.same_mask = self.bits[others] == self.bits[self.i]
        self.Ns = int(self.same_mask.sum())
        self.No = int((~self.same_mask).sum())
        self.sD = 1.0 if self.bits[self.i] == 0 else -1.0
        sa = c["sense_amplifier"]
        self.cm = np.array(sa["coefficients"], dtype=float)
        self.sm = np.array(sa["sigma_vth_V"], dtype=float)
        self.sig_os = float(np.sqrt(np.sum((self.cm * self.sm) ** 2)))
        self.Vres = float(c["resolution_margin_V"])
        self.ts = [float(t) for t in c["sense_times_ns"]]
        self.a = self.sax / (self.n * self.vt)  # lognormal shape of one leakage factor
        self.IS = 2.0 * self.n * self.bax * self.vt ** 2

    # ---- devices ----
    def i_ax(self, vd, vq, za):
        vth = self.vn + self.sax * za - self.eta * (vd - vq)
        return ekv(self.VDD - vq, vd - vq, vth, self.bax, self.n, self.vt)

    def i_pd(self, vq, zp):
        vth = self.vn + self.spd * zp - self.eta * vq
        return ekv(self.VDD, vq, vth, self.bpd, self.n, self.vt)

    def vq(self, vd, za, zp, iters=55):
        vd, za, zp = np.broadcast_arrays(np.asarray(vd, float), np.asarray(za, float), np.asarray(zp, float))
        lo = np.zeros(vd.shape)
        hi = vd.copy()
        for _ in range(iters):
            mid = 0.5 * (lo + hi)
            f = self.i_ax(vd, mid, za) - self.i_pd(mid, zp)
            up = f > 0
            lo = np.where(up, mid, lo)
            hi = np.where(up, hi, mid)
        return 0.5 * (lo + hi)

    def icell(self, vd, za, zp):
        return self.i_pd(self.vq(vd, za, zp), zp)

    def h(self, V):
        return self.IS * np.exp((-self.vn + self.eta * V) / (self.n * self.vt)) * (1.0 - np.exp(-V / self.vt))

    def vm(self, zu, zd, iters=55):
        zu, zd = np.broadcast_arrays(np.asarray(zu, float), np.asarray(zd, float))
        lo = np.zeros(zu.shape)
        hi = np.full(zu.shape, self.VDD)
        for _ in range(iters):
            v = 0.5 * (lo + hi)
            ip = ekv(self.VDD - v, self.VDD - v, self.vp + self.spu * zu - self.eta * (self.VDD - v), self.bpu, self.n, self.vt)
            idn = ekv(v, v, self.vn + self.spd * zd - self.eta * v, self.bpd, self.n, self.vt)
            low = idn < ip
            lo = np.where(low, v, lo)
            hi = np.where(low, hi, v)
        return 0.5 * (lo + hi)

    # ---- bitline voltages ----
    def setup_bitline(self, nV=481):
        Vg = np.linspace(1e-4, self.VDD, 60001)
        inv = 1.0 / self.h(Vg)
        H = np.concatenate([[0.0], np.cumsum(0.5 * (inv[1:] + inv[:-1]) * np.diff(Vg))])
        self._HV = Vg
        self._H = H[-1] - H  # int_V^VDD dV'/h, decreasing in V
        self.vspan = 0.8 * self.VDD
        self.Vp = np.linspace(self.VDD - self.vspan, self.VDD, nV)
        self.hp = self.h(self.Vp)

    def VR(self, S, t):
        x = np.asarray(S) * t / self.C
        return np.interp(-x, -self._H, self._HV)

    def VD_from_I(self, I, S, t):
        """I: (..., nV) cell current on self.Vp; returns V_D(t)."""
        f = 1.0 / (I + S * self.hp)
        dV = np.diff(self.Vp)
        T = np.concatenate([np.zeros(I.shape[:-1] + (1,)), np.cumsum(0.5 * (f[..., 1:] + f[..., :-1]) * dV, axis=-1)], axis=-1)
        T = self.C * (T[..., -1:] - T)
        nV = len(self.Vp)
        idx = np.clip((T > t).sum(axis=-1), 1, nV - 1)
        T0 = np.take_along_axis(T, (idx - 1)[..., None], -1)[..., 0]
        T1 = np.take_along_axis(T, idx[..., None], -1)[..., 0]
        fr = (T0 - t) / (T0 - T1)
        v = self.Vp[idx - 1] + fr * (self.Vp[idx] - self.Vp[idx - 1])
        return np.where(T[..., 0] > t, v, self.Vp[0] - 0.05)


# ---- sums of lognormal leakage factors ----
def log_sum_law(m, a, dy=0.008, zcut=9.5):
    """Law of y = log(sum of m iid exp(-a Z)) as grid (y, w)."""
    if m == 0:
        return np.array([-np.inf]), np.array([1.0])
    y1 = np.arange(-a * zcut, a * zcut + dy, dy)
    edges = np.concatenate([[-np.inf], 0.5 * (y1[1:] + y1[:-1]), [np.inf]])
    w1 = ndtr(edges[1:] / a) - ndtr(edges[:-1] / a)

    def trim(y, w):
        k = np.nonzero(w > 1e-280)[0]
        return y[k[0]:k[-1] + 1], w[k[0]:k[-1] + 1]

    def conv(A, B):
        ya, wa = trim(*A)
        yb, wb = trim(*B)
        lo = np.logaddexp(ya[0], yb[0])
        hi = np.logaddexp(ya[-1], yb[-1])
        y = np.arange(lo - dy, hi + 2 * dy, dy)
        L = len(y)
        w = np.zeros(L)
        for k in range(0, len(ya), 192):
            Y = np.logaddexp(ya[k:k + 192, None], yb[None, :])
            W = wa[k:k + 192, None] * wb[None, :]
            pos = (Y - y[0]) / dy
            j = np.floor(pos).astype(np.int64)
            f = pos - j
            w += np.bincount(j.ravel(), (W * (1 - f)).ravel(), minlength=L)[:L]
            w += np.bincount(j.ravel() + 1, (W * f).ravel(), minlength=L)[:L]
        return y, w

    result, power, mm = None, (y1, w1), m
    while mm:
        if mm & 1:
            result = power if result is None else conv(result, power)
        mm >>= 1
        if mm:
            power = conv(power, power)
    return trim(*result)


def access_probabilities(col, zs=0.1, nV=481, dy=0.008, nnodes=33):
    col.setup_bitline(nV)
    ys, ws = log_sum_law(col.Ns, col.a, dy)
    yo, wo = log_sum_law(col.No, col.a, dy)
    So = np.exp(yo)
    z = np.arange(-6.5, 9.5 + 1e-9, zs)
    ZA, ZP = np.meshgrid(z, z, indexing="ij")
    I = col.icell(col.Vp[None, None, :], ZA[..., None], ZP[..., None])
    phi = np.exp(-0.5 * z * z) / math.sqrt(2 * math.pi) * zs
    Wz = phi[:, None] * phi[None, :]
    Ss = np.exp(ys)
    keep = ws > 1e-40
    Ss, wss = Ss[keep], ws[keep]
    nodes = np.exp(np.linspace(math.log(Ss[0]), math.log(Ss[-1]), 33)) if len(Ss) > 1 else Ss.copy()
    if col.Ns == 0:
        Ss, wss, nodes = np.array([0.0]), np.array([1.0]), np.array([0.0])
    out = []
    xg = np.linspace(col.Vp[0] - 0.06, col.VDD, 4001)
    for t_ns in col.ts:
        t = t_ns * 1e-9
        vr = col.VR(So, t)
        G = np.empty(len(xg))
        for k0 in range(0, len(xg), 250):
            G[k0:k0 + 250] = (wo[None, :] * ndtr(-(vr[None, :] - xg[k0:k0 + 250, None] - col.Vres) / col.sig_os)).sum(axis=1)
        VDn = np.stack([col.VD_from_I(I, S, t) for S in nodes], axis=-1)
        if len(nodes) == 1:
            Gz = np.interp(VDn[..., 0], xg, G)
        else:
            pos = np.interp(np.log(Ss), np.log(nodes), np.arange(len(nodes)))
            j = np.clip(np.floor(pos).astype(int), 0, len(nodes) - 2)
            fr = pos - j
            Gz = np.zeros(ZA.shape)
            for wv, jj, f in zip(wss, j, fr):
                vd = (1 - f) * VDn[..., jj] + f * VDn[..., jj + 1]
                Gz += wv * np.interp(vd, xg, G)
        out.append(float(np.sum(Wz * Gz)))
    return out


def upset_probability(col):
    st = 0.04
    z = np.arange(-9.0, 9.0 + 1e-9, st)
    phi = np.exp(-0.5 * z * z) / math.sqrt(2 * math.pi) * st
    ZU, ZD = np.meshgrid(z, z, indexing="ij")
    VM = col.vm(ZU, ZD)
    ZA, ZP = np.meshgrid(z, z, indexing="ij")
    VQ = col.vq(col.VDD, ZA, ZP)
    xg = np.linspace(VQ.min(), VQ.max(), 6001)
    F = np.zeros_like(xg)
    for k in range(len(z)):
        zst = np.interp(xg, VM[k], z, left=-np.inf, right=np.inf)
        F += phi[k] * ndtr(zst)
    return float(np.sum(phi[:, None] * phi[None, :] * np.interp(VQ, xg, F)))


# ---- design points ----
def access_design(col, t_ns, kmax=4):
    t = t_ns * 1e-9
    a, No, Ns, so = col.a, col.No, col.Ns, col.sig_os

    def margin(za, zp, So, Ss):
        I = col.icell(col.Vp, za, zp)
        return float(col.VR(So, t) - col.VD_from_I(I, Ss, t) - col.Vres)

    results = []
    for k in range(0, min(kmax, No) + 1):
        def F(x):
            za, zp, u, v, w = x
            if k == 0:
                u = 0.0
            So = k * math.exp(-a * u) + (No - k) * math.exp(-a * v)
            Ss = Ns * math.exp(-a * w)
            m = margin(za, zp, So, Ss)
            return za * za + zp * zp + k * u * u + (No - k) * v * v + Ns * w * w + (max(m, 0.0) / so) ** 2
        starts = [[1.0, 0.5, 0.0, 0.0, 0.0], [3.0, 1.0, 0.0, -0.01, 0.01]] if k == 0 else \
                 [[0.5, 0.2, -4.0, 0.0, 0.0], [1.0, 0.3, -5.5, 0.0, 0.0], [1.5, 0.3, -7.0, 0.0, 0.0]]
        best = None
        for x0 in starts:
            r = minimize(F, np.array(x0), method="L-BFGS-B", options=dict(maxiter=400, ftol=1e-15, gtol=1e-10))
            r2 = minimize(F, r.x, method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-12, maxiter=6000, maxfev=12000))
            if best is None or r2.fun < best[0]:
                best = (r2.fun, r2.x)
        results.append((k, best[0], best[1]))
    k, f, x = min(results, key=lambda r: r[1])
    za, zp, u, v, w = x
    if k == 0:
        u = 0.0
    So = k * math.exp(-a * u) + (No - k) * math.exp(-a * v)
    Ss = Ns * math.exp(-a * w)
    m = margin(za, zp, So, Ss)
    y = (max(m, 0.0) + 2e-6) / so
    zsa = col.sD * col.cm * col.sm / so * y
    unsel = np.empty(col.N - 1)
    opp_idx = np.nonzero(~col.same_mask)[0]
    unsel[col.same_mask] = w
    unsel[opp_idx] = v
    unsel[opp_idx[:k]] = u
    return dict(za=za, zp=zp, unsel=unsel, sa=zsa, k=k, families={kk: math.sqrt(ff) for kk, ff, _ in results})


def upset_design(col):
    def g(x):
        return float(col.vq(col.VDD, x[0], x[1]) - col.vm(x[2], x[3]))
    rng = np.random.default_rng(12345)
    best = None
    for s in range(24):
        x0 = rng.normal(0.0, 2.5, 4)
        r = minimize(lambda x: float(x @ x), x0, jac=lambda x: 2 * x, method="SLSQP",
                     constraints=[{"type": "ineq", "fun": g}], options=dict(ftol=1e-15, maxiter=600))
        if g(r.x) > -1e-9 and (best is None or r.fun < best[0]):
            best = (float(r.fun), r.x.copy())
    x = best[1].copy()
    d = x / np.linalg.norm(x)
    for _ in range(200):
        if g(x) >= 2e-6:
            break
        x = x + 1e-5 * d
    return x


# ---- explicit check of a witness (per-cell sums, RK4 in time) ----
def access_margin_explicit(col, za, zp, unsel, sa, t_ns, steps=4000):
    s = np.exp(-col.sax * unsel / (col.n * col.vt))
    Ss = float(s[col.same_mask].sum())
    So = float(s[~col.same_mask].sum())
    t = t_ns * 1e-9
    dt = t / steps

    def fD(V):
        return -(float(col.icell(V, za, zp)) + Ss * float(col.h(V))) / col.C

    def fR(V):
        return -So * float(col.h(V)) / col.C
    vd = vr = col.VDD
    for _ in range(steps):
        k1 = fD(vd); k2 = fD(vd + 0.5 * dt * k1); k3 = fD(vd + 0.5 * dt * k2); k4 = fD(vd + dt * k3)
        vd += dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        k1 = fR(vr); k2 = fR(vr + 0.5 * dt * k1); k3 = fR(vr + 0.5 * dt * k2); k4 = fR(vr + dt * k3)
        vr += dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    vos = float(np.sum(col.cm * col.sm * sa))
    return vr - vd - col.Vres - col.sD * vos


def dp_json(sel, unsel, sa):
    return {"selected_cell": {"access_0": float(sel[0]), "pull_down_0": float(sel[1]),
                              "pull_up_1": float(sel[2]), "pull_down_1": float(sel[3])},
            "unselected_access": [float(v) for v in unsel],
            "sense_amplifier": [float(v) for v in sa]}


def solve_column(c):
    col = Column(c)
    probs = access_probabilities(col)
    acc = []
    for t_ns, p in zip(col.ts, probs):
        d = access_design(col, t_ns)
        m = access_margin_explicit(col, d["za"], d["zp"], d["unsel"], d["sa"], t_ns, steps=800)
        if m > 0:  # move further inside if the explicit check disagrees
            d["sa"] = d["sa"] * (1 + (m + 2e-6) / col.sig_os / max(np.linalg.norm(d["sa"]), 1e-12))
        zfull = np.concatenate([[d["za"], d["zp"], 0.0, 0.0], d["unsel"], d["sa"]])
        acc.append({"sense_time_ns": t_ns, "probability": p, "beta": float(np.linalg.norm(zfull)),
                    "design_point": dp_json([d["za"], d["zp"], 0.0, 0.0], d["unsel"], d["sa"])})
    pu = upset_probability(col)
    x = upset_design(col)
    zfull = np.concatenate([x, np.zeros(col.N - 1), np.zeros(len(col.cm))])
    ups = {"probability": pu, "beta": float(np.linalg.norm(zfull)),
           "design_point": dp_json(x, np.zeros(col.N - 1), np.zeros(len(col.cm)))}
    return {"read_access": acc, "read_upset": ups}


def main():
    with open(sys.argv[1], encoding="utf-8") as fh:
        data = json.load(fh)
    out = {name: solve_column(c) for name, c in data["columns"].items()}
    with open(sys.argv[2], "w", encoding="utf-8") as fh:
        json.dump(out, fh)


if __name__ == "__main__":
    main()
