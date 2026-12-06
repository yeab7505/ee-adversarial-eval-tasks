#!/usr/bin/env python3
"""Reference solution: impulse generator + divider identification and next-test forecast bounds.

python3 solve.py INPUT.json OUTPUT.json

Method
1. Fit each case in pole form.  The recorded voltage of a shot is U0 * P * g(t - t0) with
   g = inverse Laplace transform of 1 / ((s + p1)(s + p2)(s + p3)): the two generator poles and the
   divider pole enter symmetrically, so the fit only fixes the set {p1, p2, p3} and P.
2. Every way of naming one of the three poles the divider pole gives a candidate circuit (Rs, Rp, Cb, Td),
   recovered exactly from the pole sums and products.  Candidates that are unphysical or outside the
   stated ranges are dropped; each remaining one starts its own search.
3. Inside each candidate's region, move the model to the centre of the reading band (minimax fit), then
   push each forecast quantity up and down with SLSQP under |model - reading| <= bound at every reading,
   using a growing set of active readings (cutting planes) and a final check on all readings.
4. Report the best minimax model, its forecast, and the extreme values found over all candidates.
"""
import json
import math
import sys

import numpy as np
from scipy.optimize import brentq, least_squares, minimize

RS_RANGE = (20.0, 1000.0)
RP_RANGE = (200.0, 8000.0)
CB_RANGE = (0.3, 5.0)
TD_MIN = 0.01
T0_RANGE = (0.0, 0.2)
EDGE = 1e-7          # stay strictly inside the open ranges
MARGIN_KV = 2e-4     # keep witnesses this far inside the reading band


# ------------------------------------------------------------------ model
def gen_poles(rs, rp, cb, cg):
    al, be, ga = 1000.0 / (rs * cb), 1000.0 / (rs * cg), 1000.0 / (rp * cg)
    s, p = al + be + ga, al * ga
    d = math.sqrt(max(s * s - 4.0 * p, 0.0))
    return al, (s - d) / 2.0, (s + d) / 2.0


def triple(tau, p):
    """sum_i exp(-p_i tau) / prod_{j != i} (p_j - p_i), tau >= 0 (zero at tau = 0 with zero slope)."""
    p = list(p)
    for i in range(3):          # separate coincident poles slightly
        for j in range(i):
            if abs(p[i] - p[j]) < 1e-7 * max(p[i], p[j]):
                p[i] *= 1.0 + 2e-7
    out = np.zeros_like(tau)
    for i in range(3):
        den = 1.0
        for j in range(3):
            if j != i:
                den *= p[j] - p[i]
        out += np.exp(-p[i] * tau) / den
    return out


def shot_voltage(t, model, cg, u0, t0):
    rs, rp, cb, td = model
    al, a, b = gen_poles(rs, rp, cb, cg)
    c = 1.0 / td
    tau = np.clip(t - t0, 0.0, None)
    return u0 * al * c * triple(tau, (a, b, c))


def next_test(model, cg, dc, ustar):
    rs, rp, cb, _ = model
    al, a, b = gen_poles(rs, rp, cb + dc, cg)
    k = ustar * al / (b - a)
    u = lambda t: k * (math.exp(-a * t) - math.exp(-b * t))
    tp = math.log(b / a) / (b - a)
    pk = u(tp)
    t30 = brentq(lambda t: u(t) - 0.3 * pk, 0.0, tp, xtol=1e-14, rtol=1e-15)
    t90 = brentq(lambda t: u(t) - 0.9 * pk, 0.0, tp, xtol=1e-14, rtol=1e-15)
    return pk, 1.67 * (t90 - t30)


# ------------------------------------------------------------------ case data
class Case:
    def __init__(self, c, delta):
        self.cg = float(c["generator_capacitance_nf"])
        dv = c["divider"]
        self.td_max = dv["hv_arm_resistance_kohm"] * dv["max_stray_capacitance_pf"] / 6.0 * 1e-3
        self.names = list(c["shots"])
        self.u0 = [float(c["shots"][n]["charging_voltage_kv"]) for n in self.names]
        arr = [np.asarray(c["shots"][n]["samples"], float) for n in self.names]
        self.t = [a[:, 0] for a in arr]
        self.y = [a[:, 1] for a in arr]
        self.delta = float(delta)
        self.dc = float(c["next_test"]["added_load_capacitance_nf"])
        self.ustar = float(c["next_test"]["charging_voltage_kv"])
        self.ns = len(self.names)
        lo = [math.log(RS_RANGE[0]), math.log(RP_RANGE[0]), math.log(CB_RANGE[0]), math.log(TD_MIN)]
        hi = [math.log(RS_RANGE[1]), math.log(RP_RANGE[1]), math.log(CB_RANGE[1]), math.log(self.td_max)]
        self.lo = np.array(lo + [T0_RANGE[0]] * self.ns) + 1e-6
        self.hi = np.array(hi + [T0_RANGE[1]] * self.ns) - 1e-6

    # circuit vector z = (ln Rs, ln Rp, ln Cb, ln Td, t0_1..t0_n)
    def model(self, z):
        return tuple(float(v) for v in np.exp(z[:4]))

    def resid(self, z):
        m = self.model(z)
        return np.concatenate([shot_voltage(t, m, self.cg, u0, t0) - y
                               for t, y, u0, t0 in zip(self.t, self.y, self.u0, z[4:])])

    def quantity(self, z, qi):
        return next_test(self.model(z), self.cg, self.dc, self.ustar)[qi]


# ------------------------------------------------------------------ step 1: pole-form fit
def pole_resid(case, w):
    p = np.exp(w[:3])
    scale = math.exp(w[3])
    return np.concatenate([u0 * scale * triple(np.clip(t - t0, 0.0, None), p) - y
                           for t, y, u0, t0 in zip(case.t, case.y, case.u0, w[4:])])


def pole_fit(case):
    # tail pole from the late readings, then a coarse grid over the two fast poles
    t, y, u0 = case.t[0], case.y[0], case.u0[0]
    late = (t > 30.0) & (np.abs(y) > 5.0)
    slope = np.polyfit(t[late], np.log(np.abs(y[late])), 1)[0]
    p1 = max(-slope, 1e-3)
    best = None
    for p2 in np.geomspace(0.8, 40.0, 9):
        for p3 in np.geomspace(2.0, 100.0, 9):
            if p3 <= p2 * 1.3:
                continue
            g = triple(np.clip(t - 0.08, 0.0, None), (p1, p2, p3))
            scale = float(np.dot(g, y) / (u0 * np.dot(g, g)))
            if scale <= 0:
                continue
            r = np.sum((u0 * scale * g - y) ** 2)
            if best is None or r < best[0]:
                best = (r, p2, p3, scale)
    _, p2, p3, scale = best
    starts = [np.r_[np.log([p1, p2, p3, scale]), [0.08] * case.ns]]
    fits = []
    lb = np.r_[[-12.0] * 4, [T0_RANGE[0]] * case.ns]
    ub = np.r_[[12.0] * 4, [T0_RANGE[1]] * case.ns]
    for w0 in starts:
        sol = least_squares(lambda w: pole_resid(case, w), w0, bounds=(lb, ub), x_scale="jac",
                            xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=4000)
        fits.append((float(np.sum(sol.fun ** 2)), sol.x))
    fits.sort(key=lambda f: f[0])
    return fits[0][1]


# ------------------------------------------------------------------ step 2: circuits from the pole set
def circuits_from_poles(case, w):
    p = sorted(np.exp(w[:3]))
    scale = math.exp(w[3])
    out = []
    for k in range(3):
        c = p[k]
        a, b = [p[j] for j in range(3) if j != k]
        al = scale / c
        ga = a * b / al
        be = a + b - al - ga
        if be <= 0 or ga <= 0 or al <= 0:
            continue
        rs = 1000.0 / (be * case.cg)
        rp = 1000.0 / (ga * case.cg)
        cb = 1000.0 / (rs * al)
        td = 1.0 / c
        z = np.r_[np.log([rs, rp, cb, td]), w[4:]]
        if np.all(z > case.lo) and np.all(z < case.hi):
            out.append(z)
    return out


# ------------------------------------------------------------------ step 3: minimax centre and extremes
def _scaled(case):
    sc = np.r_[[1.0] * 4, [10.0] * case.ns]   # t0 in units of 0.1 us
    return sc


def minimax(case, z0):
    sc = _scaled(case)
    x0 = np.r_[z0 * sc, np.max(np.abs(case.resid(z0)))]

    def con(x):
        r = case.resid(x[:-1] / sc)
        return np.r_[x[-1] - r, x[-1] + r]

    bnds = list(zip(case.lo * sc, case.hi * sc)) + [(0.0, None)]
    sol = minimize(lambda x: x[-1], x0, jac=lambda x: np.r_[np.zeros(len(x) - 1), 1.0], method="SLSQP",
                   constraints=[{"type": "ineq", "fun": con}], bounds=bnds,
                   options={"maxiter": 200, "ftol": 1e-12})
    z = sol.x[:-1] / sc
    z = np.clip(z, case.lo, case.hi)
    return z, float(np.max(np.abs(case.resid(z))))


def extreme(case, z0, qi, sign):
    """sign = +1 maximise, -1 minimise quantity qi over the reading band, starting inside it."""
    sc = _scaled(case)
    lim = case.delta - 2.0 * MARGIN_KV      # optimise slightly inside the band ...
    accept = case.delta - MARGIN_KV         # ... and accept anything inside this
    z_best = z0.copy()
    v_best = case.quantity(z0, qi)
    norm = max(abs(v_best), 1e-9)
    active = np.zeros(sum(len(t) for t in case.t), bool)
    x = z0 * sc
    for _ in range(15):
        active |= np.abs(case.resid(x / sc)) > 0.25 * case.delta
        idx = np.flatnonzero(active)

        def con(xx, idx=idx):
            r = case.resid(xx / sc)[idx]
            return np.r_[lim - r, lim + r]

        sol = minimize(lambda xx: -sign * case.quantity(xx / sc, qi) / norm, x, method="SLSQP",
                       constraints=[{"type": "ineq", "fun": con}],
                       bounds=list(zip(case.lo * sc, case.hi * sc)), options={"maxiter": 150, "ftol": 1e-14})
        xn = np.clip(sol.x, case.lo * sc, case.hi * sc)
        r_new = case.resid(xn / sc)
        if np.max(np.abs(r_new)) > accept:
            # step back along the segment from the last accepted point until every reading is inside
            xa = z_best * sc
            lo_l, hi_l = 0.0, 1.0
            for _ in range(40):
                mid = 0.5 * (lo_l + hi_l)
                if np.max(np.abs(case.resid((xa + mid * (xn - xa)) / sc))) <= accept:
                    lo_l = mid
                else:
                    hi_l = mid
            active |= np.abs(r_new) > 0.25 * case.delta
            xn = xa + lo_l * (xn - xa)
        v = case.quantity(xn / sc, qi)
        improved = sign * (v - v_best) > 1e-12 * norm
        if sign * (v - v_best) >= 0:
            z_best, v_best = xn / sc, v
        x = xn
        if not improved and np.all(active[np.abs(case.resid(x / sc)) > 0.25 * case.delta]):
            break
    return z_best, v_best


# ------------------------------------------------------------------ output
def to_json(case, z):
    rs, rp, cb, td = case.model(z)
    return {"front_resistance_ohm": rs, "tail_resistance_ohm": rp, "load_capacitance_nf": cb,
            "divider_response_time_us": td,
            "firing_delays_us": {n: float(t0) for n, t0 in zip(case.names, z[4:])}}


QUANT = ("peak_voltage_kv", "front_time_us")


def solve_case(raw, delta):
    case = Case(raw, delta)
    w = pole_fit(case)
    centres = []
    for z in circuits_from_poles(case, w):
        zc, worst = minimax(case, z)
        if worst <= case.delta - MARGIN_KV:
            centres.append((worst, zc))
    if not centres:
        raise RuntimeError("no circuit inside the stated ranges fits the readings")
    centres.sort(key=lambda c: c[0])
    best = centres[0][1]
    pred = next_test(case.model(best), case.cg, case.dc, case.ustar)
    bounds = {}
    for qi, q in enumerate(QUANT):
        lows, highs = [], []
        for _, zc in centres:
            lows.append(extreme(case, zc, qi, -1))
            highs.append(extreme(case, zc, qi, +1))
        lo = min(lows, key=lambda e: e[1])
        hi = max(highs, key=lambda e: e[1])
        bounds[q] = {"lower": {"value": float(lo[1]), "model": to_json(case, lo[0])},
                     "upper": {"value": float(hi[1]), "model": to_json(case, hi[0])}}
    return {"best_model": to_json(case, best),
            "forecast": {q: float(v) for q, v in zip(QUANT, pred)},
            "forecast_bounds": bounds}


def main():
    inp, outp = sys.argv[1], sys.argv[2]
    with open(inp, encoding="utf-8") as fh:
        data = json.load(fh)
    delta = data["reading_error_bound_kv"]
    res = {name: solve_case(c, delta) for name, c in data["cases"].items()}
    with open(outp, "w", encoding="utf-8") as fh:
        json.dump(res, fh)


if __name__ == "__main__":
    main()
