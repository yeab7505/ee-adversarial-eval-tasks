"""Stand-alone check of the stored data (Python standard library only).

Run from the task root:  python3 tests/provenance/check_truth.py
It uses the closed (partial-fraction) form of the record and of the next-test voltage, a third evaluation
independent of generate_cases.py (eigen-decomposition) and of the verifier (DOP853). It checks that
- every stored reading is a multiple of 0.01 kV and the generating model of every case lies in S;
- the swapped-pole circuit of every case reproduces the generating record and, when it lies inside the
  stated ranges, lies in S with the generating firing delays;
- every reference witness (tests/data/reference_extremes.json) lies strictly inside the ranges and in S,
  and gives its stored value;
- the generating forecast lies between the stored lower and upper extremes.
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
QUANT = ("peak_voltage_kv", "front_time_us")
KEYS = ("front_resistance_ohm", "tail_resistance_ohm", "load_capacitance_nf", "divider_response_time_us")


def gen_poles(rs, rp, cb, cg):
    al, be, ga = 1000.0 / (rs * cb), 1000.0 / (rs * cg), 1000.0 / (rp * cg)
    s, p = al + be + ga, al * ga
    d = math.sqrt(s * s - 4.0 * p)
    return al, (s - d) / 2.0, (s + d) / 2.0


def divider(t, rs, rp, cb, td, cg, u0, t0):
    al, a, b = gen_poles(rs, rp, cb, cg)
    c = 1.0 / td
    tau = t - t0
    if tau <= 0.0:
        return 0.0
    poles = (a, b, c)
    tot = 0.0
    for i, pi in enumerate(poles):
        den = 1.0
        for j, pj in enumerate(poles):
            if j != i:
                den *= pj - pi
        tot += math.exp(-pi * tau) / den
    return u0 * al * c * tot


def next_test(rs, rp, cb, cg, dc, ustar):
    al, a, b = gen_poles(rs, rp, cb + dc, cg)
    u = lambda t: ustar * al * (math.exp(-a * t) - math.exp(-b * t)) / (b - a)
    tp = math.log(b / a) / (b - a)
    pk = u(tp)

    def cross(level):
        lo, hi = 0.0, tp
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if u(mid) < level * pk:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    return pk, 1.67 * (cross(0.9) - cross(0.3))


def worst(case, rs, rp, cb, td, t0s):
    cg = case["generator_capacitance_nf"]
    w = 0.0
    for n, shot in case["shots"].items():
        for t, r in shot["samples"]:
            w = max(w, abs(divider(t, rs, rp, cb, td, cg, shot["charging_voltage_kv"], t0s[n]) - r))
    return w


def inside(case, rs, rp, cb, td, t0s):
    d = case["divider"]
    tdmax = d["hv_arm_resistance_kohm"] * d["max_stray_capacitance_pf"] / 6000.0
    return (20 < rs < 1000 and 200 < rp < 8000 and 0.3 < cb < 5 and 0.01 < td < tdmax
            and all(0 < v < 0.2 for v in t0s.values()))


def main():
    gen = json.loads((ROOT / "tests/data/generating_parameters.json").read_text())
    ref_path = ROOT / "tests/data/reference_extremes.json"
    ref = json.loads(ref_path.read_text()) if ref_path.exists() else {}
    files = [ROOT / "environment/data/impulse_shot_records.json", ROOT / "tests/data/heldout_shot_records.json"]
    bad = 0
    for f in files:
        data = json.loads(f.read_text())
        delta = data["reading_error_bound_kv"]
        for name, case in data["cases"].items():
            g = gen[name]
            m, t0s = g["model"], g["firing_delays_us"]
            cg = case["generator_capacitance_nf"]
            ok_round = all(abs(r * 100 - round(r * 100)) < 1e-6 for s in case["shots"].values() for _, r in s["samples"])
            w = worst(case, m["rs"], m["rp"], m["cb"], m["td"], t0s)
            ok = ok_round and w <= delta and inside(case, m["rs"], m["rp"], m["cb"], m["td"], t0s)
            sw = g["swapped_image"]
            twin_gap = max(abs(divider(t, sw["rs"], sw["rp"], sw["cb"], sw["td"], cg, s["charging_voltage_kv"], t0s[n])
                               - divider(t, m["rs"], m["rp"], m["cb"], m["td"], cg, s["charging_voltage_kv"], t0s[n]))
                           for n, s in case["shots"].items() for t, _ in s["samples"])
            ok = ok and twin_gap < 1e-6
            line = f"{name}: truth worst {w:.4f} kV, twin record gap {twin_gap:.1e} kV"
            if g["swapped_image_inside_ranges"]:
                wt = worst(case, sw["rs"], sw["rp"], sw["cb"], sw["td"], t0s)
                ok = ok and wt <= delta and inside(case, sw["rs"], sw["rp"], sw["cb"], sw["td"], t0s)
                line += f", twin worst {wt:.4f} kV (inside ranges)"
            else:
                line += ", twin outside ranges"
            if name in ref:
                nt = case["next_test"]
                fc = next_test(m["rs"], m["rp"], m["cb"], cg, nt["added_load_capacitance_nf"], nt["charging_voltage_kv"])
                for qi, q in enumerate(QUANT):
                    lo, hi = ref[name][q]["lower"], ref[name][q]["upper"]
                    ok = ok and lo["value"] <= fc[qi] <= hi["value"]
                    for side in (lo, hi):
                        md = side["model"]
                        p = [md[k] for k in KEYS]
                        ww = worst(case, *p, md["firing_delays_us"])
                        v = next_test(p[0], p[1], p[2], cg, nt["added_load_capacitance_nf"], nt["charging_voltage_kv"])[qi]
                        ok = ok and ww <= delta and inside(case, *p, md["firing_delays_us"]) and abs(v - side["value"]) < 1e-6
                    line += f"; {q} [{lo['value']:.5f}, {hi['value']:.5f}] witnesses ok"
            print(("OK   " if ok else "FAIL ") + line)
            bad += not ok
    print("all checks pass" if bad == 0 else f"{bad} case(s) failed")
    raise SystemExit(1 if bad else 0)


if __name__ == "__main__":
    main()
