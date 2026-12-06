"""Best-known extremes of the next-test forecast over S for every held-out case.

Run from the task root:  python3 tests/provenance/reference_bounds.py   (about 10-20 min on one core)
Independent of the shipped solution program: the record is evaluated by a matrix eigen-decomposition (as in
generate_cases.py), the forecast on a fine time grid refined by golden-section search (peak) and bisection
(30 % and 90 % crossings), and every search runs SLSQP with ALL readings as constraints in linear (not log)
circuit coordinates.

Seeds per case
- "generating": the generating parameters (tests/data/generating_parameters.json);
- "swapped": the circuit with the divider pole and the fast generator pole exchanged, when it lies inside
  the stated ranges;
- "blind-k": N_BLIND log-uniform random starts over the stated ranges, each fitted by least squares and then
  moved to the minimax centre. Each one that lands in S is counted in the family of the named seed whose T_d
  is within 2 % of its own; it seeds its own extremes search only when no named seed is that close (on the
  shipped cases every blind start fell in a named family, so none did).
Each extreme is the best value over the seeds searched; the seed that found it is recorded.
"""
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize

ROOT = Path(__file__).resolve().parents[2]
N_BLIND = 24
RNG_SEED = 7
RS, RP, CB, TD_MIN, T0 = (20.0, 1000.0), (200.0, 8000.0), (0.3, 5.0), 0.01, (0.0, 0.2)
QUANT = ("peak_voltage_kv", "front_time_us")
INSIDE = 3e-4  # witnesses kept this far inside the reading band (kV)


def amat(rs, rp, cb, td, cg):
    k = 1000.0
    return np.array([[-k / (rp * cg) - k / (rs * cg), k / (rs * cg), 0.0],
                     [k / (rs * cb), -k / (rs * cb), 0.0],
                     [0.0, 1.0 / td, -1.0 / td]])


def divider_output(t, m, cg, u0, t0):
    w, v = np.linalg.eig(amat(m[0], m[1], m[2], m[3], cg))
    c = np.linalg.solve(v, np.array([u0, 0.0, 0.0]))
    tt = np.clip(t - t0, 0.0, None)
    return (v[2][None, :] * c[None, :] * np.exp(w[None, :] * tt[:, None])).sum(-1).real


def object_voltage(t, m, cg, cb_total, u0):
    a = amat(m[0], m[1], cb_total, 1.0, cg)[:2, :2]
    w, v = np.linalg.eig(a)
    c = np.linalg.solve(v, np.array([u0, 0.0]))
    return (v[1][None, :] * c[None, :] * np.exp(w[None, :] * t[:, None])).sum(-1).real


def forecast(m, cg, dc, ustar):
    t = np.linspace(0.0, 12.0, 24001)
    u = object_voltage(t, m, cg, m[2] + dc, ustar)
    k = int(np.argmax(u))
    f = lambda tt: float(object_voltage(np.array([tt]), m, cg, m[2] + dc, ustar)[0])
    # golden-section refine of the peak, bisection of the 30 % and 90 % crossings
    lo, hi = t[max(k - 1, 0)], t[min(k + 1, t.size - 1)]
    g = (math.sqrt(5) - 1) / 2
    for _ in range(80):
        x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if f(x1) > f(x2):
            hi = x2
        else:
            lo = x1
    pk = f(0.5 * (lo + hi))

    def cross(level):
        j = int(np.argmax(u >= level * pk))
        a, b = t[j - 1], t[j]
        for _ in range(80):
            mid = 0.5 * (a + b)
            if f(mid) < level * pk:
                a = mid
            else:
                b = mid
        return 0.5 * (a + b)

    return pk, 1.67 * (cross(0.9) - cross(0.3))


class Case:
    def __init__(self, c, delta):
        self.cg = c["generator_capacitance_nf"]
        d = c["divider"]
        self.tdmax = d["hv_arm_resistance_kohm"] * d["max_stray_capacitance_pf"] / 6 * 1e-3
        self.names = list(c["shots"])
        self.u0 = [c["shots"][n]["charging_voltage_kv"] for n in self.names]
        self.s = [np.array(c["shots"][n]["samples"]) for n in self.names]
        self.delta = delta
        self.dc = c["next_test"]["added_load_capacitance_nf"]
        self.us = c["next_test"]["charging_voltage_kv"]
        n = len(self.names)
        # linear coordinates scaled to O(1): Rs/100, Rp/1000, Cb, Td*10, t0*10
        self.scale = np.r_[100.0, 1000.0, 1.0, 0.1, [0.1] * n]
        lo = np.r_[RS[0], RP[0], CB[0], TD_MIN, [T0[0]] * n]
        hi = np.r_[RS[1], RP[1], CB[1], self.tdmax, [T0[1]] * n]
        span = hi - lo
        self.lo, self.hi = (lo + 1e-6 * span) / self.scale, (hi - 1e-6 * span) / self.scale

    def phys(self, x):
        p = np.asarray(x) * self.scale
        return p[:4], p[4:]

    def resid(self, x):
        m, t0 = self.phys(x)
        return np.concatenate([divider_output(s[:, 0], m, self.cg, u0, a) - s[:, 1]
                               for s, u0, a in zip(self.s, self.u0, t0)])

    def q(self, x, qi):
        return forecast(self.phys(x)[0], self.cg, self.dc, self.us)[qi]

    def to_json(self, x):
        m, t0 = self.phys(x)
        return {"front_resistance_ohm": float(m[0]), "tail_resistance_ohm": float(m[1]),
                "load_capacitance_nf": float(m[2]), "divider_response_time_us": float(m[3]),
                "firing_delays_us": {n: float(v) for n, v in zip(self.names, t0)}}


def centre(case, x0):
    """Minimax fit: smallest e with |r| <= e on all readings."""
    def cons(v):
        r = case.resid(v[:-1])
        return np.r_[v[-1] - r, v[-1] + r]
    v0 = np.r_[x0, np.max(np.abs(case.resid(x0)))]
    sol = minimize(lambda v: v[-1], v0, method="SLSQP", constraints=[{"type": "ineq", "fun": cons}],
                   bounds=list(zip(case.lo, case.hi)) + [(0, None)], options={"maxiter": 300, "ftol": 1e-12})
    x = np.clip(sol.x[:-1], case.lo, case.hi)
    return x, float(np.max(np.abs(case.resid(x))))


def push(case, x0, qi, sign):
    lim = case.delta - INSIDE
    cons = [{"type": "ineq", "fun": lambda v: np.r_[lim - case.resid(v), lim + case.resid(v)]}]
    best_x, best_v = x0, case.q(x0, qi)
    x = x0
    for _ in range(4):
        sol = minimize(lambda v: -sign * case.q(v, qi) / abs(best_v), x, method="SLSQP", constraints=cons,
                       bounds=list(zip(case.lo, case.hi)), options={"maxiter": 200, "ftol": 1e-14})
        xn = np.clip(sol.x, case.lo, case.hi)
        if np.max(np.abs(case.resid(xn))) > lim + 1e-6:
            break
        v = case.q(xn, qi)
        if sign * (v - best_v) <= 1e-9 * abs(best_v):
            if sign * (v - best_v) > 0:
                best_x, best_v = xn, v
            break
        best_x, best_v, x = xn, v, xn
    return best_x, best_v


def main():
    data = json.loads((ROOT / "tests/data/heldout_shot_records.json").read_text())
    gen = json.loads((ROOT / "tests/data/generating_parameters.json").read_text())
    rng = np.random.default_rng(RNG_SEED)
    out, log = {}, {}
    for name, raw in data["cases"].items():
        t_start = time.time()
        case = Case(raw, data["reading_error_bound_kv"])
        g = gen[name]
        seeds = {"generating": [g["model"][k] for k in ("rs", "rp", "cb", "td")]}
        if g["swapped_image_inside_ranges"]:
            seeds["swapped"] = [g["swapped_image"][k] for k in ("rs", "rp", "cb", "td")]
        t0g = [g["firing_delays_us"][n] for n in case.names]
        starts = {k: np.r_[v, t0g] / case.scale for k, v in seeds.items()}
        blind = {"n": N_BLIND, "reached_S": 0, "td_us_of_those": []}
        for k in range(N_BLIND):
            u = rng.uniform(size=4 + len(case.names))
            lo, hi = case.lo * case.scale, case.hi * case.scale
            p = np.r_[np.exp(np.log(lo[:4]) + u[:4] * (np.log(hi[:4]) - np.log(lo[:4]))),
                      lo[4:] + u[4:] * (hi[4:] - lo[4:])]
            sol = least_squares(case.resid, p / case.scale, bounds=(case.lo, case.hi), x_scale="jac", max_nfev=600)
            xc, worst = centre(case, sol.x)
            if worst <= case.delta - INSIDE:
                blind["reached_S"] += 1
                blind["td_us_of_those"].append(round(float(xc[3] * case.scale[3]), 4))
                starts[f"blind-{k}"] = xc
        centres = {}
        for k, x0 in starts.items():
            xc, worst = centre(case, x0)
            if worst <= case.delta - INSIDE:
                centres[k] = xc
        res = {}
        for qi, q in enumerate(QUANT):
            res[q] = {}
            for side, sign in (("lower", -1), ("upper", 1)):
                cand = []
                for k, xc in centres.items():
                    if k.startswith("blind") and any(abs(xc[3] - centres[j][3]) < 0.02 * xc[3]
                                                     for j in centres if not j.startswith("blind")):
                        continue  # same family as a named seed: already searched
                    x, v = push(case, xc, qi, sign)
                    cand.append((sign * v, k, x, v))
                cand.sort(key=lambda c: -c[0])
                _, k, x, v = cand[0]
                res[q][side] = {"value": float(v), "seed": k, "model": case.to_json(x),
                                "max_abs_residual_kv": float(np.max(np.abs(case.resid(x))))}
        out[name] = res
        log[name] = {"blind_starts": blind, "seeds_in_S": sorted(centres), "seconds": round(time.time() - t_start, 1)}
        print(name, json.dumps(log[name]), {q: (round(res[q]["lower"]["value"], 5), round(res[q]["upper"]["value"], 5))
                                            for q in QUANT}, flush=True)
    (ROOT / "tests/data/reference_extremes.json").write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
    (ROOT / "tests/data/reference_search_log.json").write_text(json.dumps(log, indent=1), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
