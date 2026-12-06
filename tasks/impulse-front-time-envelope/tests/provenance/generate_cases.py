"""Generate the impulse-generator shot records (example input and held-out input).

Run from the task root:  python3 tests/provenance/generate_cases.py
Every case is author-chosen (table CASES below, reasons in README.md); no case was screened or redrawn.
Reading noise is uniform in +-0.9 x the reading error bound, then rounded to 0.01 kV, seed 20261119.

Model (instruction.md): single-stage equivalent impulse generator (Cg charged to U0, front resistor Rs,
tail resistor Rp across Cg, load Cb) observed through a first-order measuring system of response time Td.
Units: us, ohm, nF, kV, kohm, pF.  1/(R C) in 1/us is 1000 / (R[ohm] C[nF]).
The noise-free record is evaluated here with a matrix exponential (eigen-decomposition); the verifier
integrates the same equations independently with DOP853.
"""
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SEED = 20261119
DELTA_KV = 0.5
T_FRONT = np.round(-0.5 + 0.01 * np.arange(451), 2)     # -0.5 ... 4.0 us
T_TAIL = np.round(4.25 + 0.25 * np.arange(384), 2)      # 4.25 ... 100 us
TIMES = np.concatenate([T_FRONT, T_TAIL])

# name: Cg nF, Rs ohm, Rp ohm, Cb nF, Td us, R1 kohm, Ce_max pF, shots [(name, U0 kV, t0 us)], (dC nF, U* kV)
CASES = {
    # ---- example input (environment/data) ----
    "hall_north_12_stage": dict(cg=22.0, rs=320.0, rp=2900.0, cb=1.15, td=0.060, r1=14.0, ce=145.0,
                                shots=[("level_50", 380.0, 0.081), ("level_75", 560.0, 0.043)], nxt=(0.9, 1150.0)),
    "hall_south_8_stage": dict(cg=16.0, rs=410.0, rp=3900.0, cb=0.95, td=0.040, r1=12.0, ce=165.0,
                               shots=[("pos_low", 300.0, 0.122), ("neg_low", -320.0, 0.058), ("pos_mid", 480.0, 0.017)],
                               nxt=(1.4, 980.0)),
    # ---- held-out input (tests/data) ----
    "gen_a_transformer_bushing": dict(cg=20.0, rs=300.0, rp=3000.0, cb=1.20, td=0.050, r1=16.0, ce=128.0,
                                      shots=[("s1", 400.0, 0.071), ("s2", -550.0, 0.118), ("s3", 700.0, 0.032)],
                                      nxt=(1.0, 1200.0)),
    "gen_b_gis_spacer": dict(cg=25.0, rs=250.0, rp=2500.0, cb=1.50, td=0.120, r1=20.0, ce=118.0,
                             shots=[("s1", 450.0, 0.150), ("s2", 620.0, 0.064)], nxt=(1.6, 1500.0)),
    "gen_c_cable_termination": dict(cg=15.0, rs=400.0, rp=4000.0, cb=1.00, td=0.030, r1=15.0, ce=140.0,
                                    shots=[("s1", -350.0, 0.040), ("s2", 520.0, 0.095), ("s3", -610.0, 0.181)],
                                    nxt=(0.6, 1000.0)),
    "gen_d_post_insulator": dict(cg=30.0, rs=180.0, rp=2150.0, cb=2.00, td=0.080, r1=18.0, ce=122.0,
                                 shots=[("s1", 500.0, 0.027), ("s2", 750.0, 0.109)], nxt=(2.2, 1800.0)),
    "gen_e_surge_arrester": dict(cg=35.0, rs=160.0, rp=1800.0, cb=2.50, td=0.025, r1=17.0, ce=150.0,
                                 shots=[("s1", 420.0, 0.133), ("s2", -480.0, 0.012), ("s3", 640.0, 0.076)],
                                 nxt=(1.2, 1600.0)),
    "gen_f_instrument_transformer": dict(cg=12.0, rs=450.0, rp=5000.0, cb=0.80, td=0.070, r1=13.0, ce=168.0,
                                         shots=[("s1", -300.0, 0.091), ("s2", 460.0, 0.168)], nxt=(0.5, 900.0)),
}
EXAMPLE = ("hall_north_12_stage", "hall_south_8_stage")
BOX = {"rs": (20.0, 1000.0), "rp": (200.0, 8000.0), "cb": (0.3, 5.0), "td_min": 0.01, "t0": (0.0, 0.2)}


def amat(rs, rp, cb, td, cg):
    k = 1000.0
    return np.array([[-k / (rp * cg) - k / (rs * cg), k / (rs * cg), 0.0],
                     [k / (rs * cb), -k / (rs * cb), 0.0],
                     [0.0, 1.0 / td, -1.0 / td]])


def record(t, rs, rp, cb, td, cg, u0, t0):
    w, v = np.linalg.eig(amat(rs, rp, cb, td, cg))
    c = np.linalg.solve(v, np.array([u0, 0.0, 0.0]))
    tt = np.clip(t - t0, 0.0, None)
    return (v[2][None, :] * c[None, :] * np.exp(w[None, :] * tt[:, None])).sum(-1).real


def swapped_image(rs, rp, cb, td, cg):
    """Circuit whose divider pole and fast generator pole are exchanged (same record). None if unphysical."""
    al, be, ga = 1000 / (rs * cb), 1000 / (rs * cg), 1000 / (rp * cg)
    s, p = al + be + ga, al * ga
    d = math.sqrt(s * s - 4 * p)
    a, b = (s - d) / 2, (s + d) / 2
    c = 1 / td
    al2 = al * c / b
    ga2 = a * c / al2
    be2 = a + c - al2 - ga2
    if be2 <= 0 or ga2 <= 0:
        return None
    rs2 = 1000 / (be2 * cg)
    return dict(rs=rs2, rp=1000 / (ga2 * cg), cb=1000 / (rs2 * al2), td=1 / b)


def inside(m, tdmax):
    return (BOX["rs"][0] < m["rs"] < BOX["rs"][1] and BOX["rp"][0] < m["rp"] < BOX["rp"][1]
            and BOX["cb"][0] < m["cb"] < BOX["cb"][1] and BOX["td_min"] < m["td"] < tdmax)


def main():
    rng = np.random.default_rng(SEED)
    example, held, truth = {}, {}, {}
    for name, c in CASES.items():
        tdmax = c["r1"] * c["ce"] / 6 * 1e-3
        shots = {}
        for sname, u0, t0 in c["shots"]:
            y = record(TIMES, c["rs"], c["rp"], c["cb"], c["td"], c["cg"], u0, t0)
            y = np.round(y + rng.uniform(-0.9, 0.9, TIMES.size) * DELTA_KV, 2)
            shots[sname] = {"charging_voltage_kv": u0,
                            "samples": [[float(t), float(v) + 0.0] for t, v in zip(TIMES, y)]}
        case = {"generator_capacitance_nf": c["cg"],
                "divider": {"hv_arm_resistance_kohm": c["r1"], "max_stray_capacitance_pf": c["ce"]},
                "shots": shots,
                "next_test": {"added_load_capacitance_nf": c["nxt"][0], "charging_voltage_kv": c["nxt"][1]}}
        tw = swapped_image(c["rs"], c["rp"], c["cb"], c["td"], c["cg"])
        truth[name] = {"model": {k: c[k] for k in ("rs", "rp", "cb", "td")},
                       "firing_delays_us": {s: t0 for s, _, t0 in c["shots"]},
                       "divider_response_time_max_us": tdmax,
                       "swapped_image": tw, "swapped_image_inside_ranges": bool(tw and inside(tw, tdmax))}
        (example if name in EXAMPLE else held)[name] = case
        print(f"{name:30s} tdmax {tdmax:.4f} twin {None if tw is None else {k: round(v, 4) for k, v in tw.items()}}"
              f" inside {truth[name]['swapped_image_inside_ranges']}")
    head = {"reading_error_bound_kv": DELTA_KV}
    (ROOT / "environment/data").mkdir(parents=True, exist_ok=True)
    (ROOT / "tests/data").mkdir(parents=True, exist_ok=True)
    (ROOT / "environment/data/impulse_shot_records.json").write_text(
        json.dumps({**head, "cases": example}), encoding="utf-8", newline="\n")
    (ROOT / "tests/data/heldout_shot_records.json").write_text(
        json.dumps({**head, "cases": held}), encoding="utf-8", newline="\n")
    (ROOT / "tests/data/generating_parameters.json").write_text(
        json.dumps(truth, indent=1), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
