#!/usr/bin/env python3
"""Deterministic construction of the SRAM column cases (public example and the three columns of the invocation).

Physical construction
---------------------
Each case is one bitline pair of a 6T SRAM array in a 28 nm-class bulk process at the hot sensing corner
(100-125 C).  Every input is drawn uniformly from the ranges below; each range is quoted in README.md with its
source.

* supply 0.80-0.95 V; temperature 373.15-398.15 K; slope factor n 1.2-1.4; DIBL coefficient 0.05-0.10 V/V;
  NMOS threshold 0.24-0.29 V, PMOS threshold magnitude 0.28-0.34 V (low-threshold cell devices at the hot corner).
* access-transistor beta 1.4e-4-2.0e-4 A/V^2; pull-down / access (cell ratio) 1.6-2.2; pull-up / access 0.4-0.6.
* threshold sigma (Pelgrom, A_VT 2-2.5 mV um over W L of 28 nm-class cell devices): access 50-60 mV,
  pull-down 40-55 mV, pull-up 40-55 mV.
* N cells per bitline in {256, 320, 384, 448, 512}; bitline capacitance 0.12-0.25 fF per cell plus 5-15 fF.
* stored data: each bit is 1 with a probability drawn from 0.3-0.7; selected cell uniform.
* latch-type sense amplifier with 4 or 6 devices (input pair, cross-coupled pair, optional load pair);
  input-referred coefficients 1.0-1.3 (input pair), 0.3-0.6, 0.2-0.4; device sigma 6-10 mV.
* resolution margin 5-20 mV.
* sense times: the three times at which the nominal differential (every z = 0) reaches d1, d2, d3, with
  d1 in 130-150 mV, d2 in 175-195 mV and d3 in 250-280 mV, rounded to 1 ps.  They span the usual sensing window
  from the earliest firing a designer would consider to a slow, conservative timing.

Acceptance (identical for the public example and the three columns of the invocation, and stated in the
instruction as properties of every column):

1. every read-access probability and the read-upset probability lies in [1e-11, 1e-7] (the bit-cell regime of a
   megabit array at 90-99.9 % yield);
2. for every read-access event, the minimum norm over the failure set is isolated: every other local minimum found by the
   reference enumeration (that is not the same point up to a permutation of equal-data unselected cells) is at
   least 1 % larger.  A design point is a single well-defined physical object only under this condition.

Rejection reasons are printed.  Writes ../verification/public.json, heldout.json, truth.json and the environment
copy of the public example.
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reference_bounds import Ref, access_probability, reference_for_case, upset_probability  # noqa: E402

SEED = 20261112
P_LO, P_HI = 1e-11, 1e-7
ISOLATION = 0.01


def draw(rng):
    N = int(rng.choice([256, 320, 384, 448, 512]))
    p1 = rng.uniform(0.3, 0.7)
    bits = (rng.random(N) < p1).astype(int).tolist()
    bax = rng.uniform(1.4e-4, 2.0e-4)
    nsa = int(rng.choice([4, 6]))
    cin = rng.uniform(1.0, 1.3)
    coeff = [cin, -cin, rng.uniform(0.3, 0.6), -rng.uniform(0.3, 0.6)]
    if nsa == 6:
        coeff += [rng.uniform(0.2, 0.4), -rng.uniform(0.2, 0.4)]
    return {
        "supply_voltage_V": round(rng.uniform(0.80, 0.95), 3),
        "temperature_K": round(rng.uniform(373.15, 398.15), 2),
        "slope_factor": round(rng.uniform(1.2, 1.4), 3),
        "dibl_coefficient": round(rng.uniform(0.05, 0.10), 3),
        "nmos_vth0_V": round(rng.uniform(0.24, 0.29), 4),
        "pmos_vth0_V": round(rng.uniform(0.28, 0.34), 4),
        "beta_A_per_V2": {"access": float("%.4g" % bax), "pull_down": float("%.4g" % (bax * rng.uniform(1.6, 2.2))),
                          "pull_up": float("%.4g" % (bax * rng.uniform(0.4, 0.6)))},
        "sigma_vth_V": {"access": round(rng.uniform(0.050, 0.060), 4), "pull_down": round(rng.uniform(0.040, 0.055), 4),
                        "pull_up": round(rng.uniform(0.040, 0.055), 4)},
        "bitline_capacitance_F": float("%.4g" % (rng.uniform(0.12e-15, 0.25e-15) * N + rng.uniform(5e-15, 15e-15))),
        "stored_bits": bits,
        "selected_cell": int(rng.integers(0, N)),
        "sense_amplifier": {"coefficients": [round(float(x), 3) for x in coeff],
                            "sigma_vth_V": [round(float(rng.uniform(0.006, 0.010)), 4) for _ in range(nsa)]},
        "resolution_margin_V": round(rng.uniform(0.005, 0.020), 4),
        "_targets_mV": [rng.uniform(130, 150), rng.uniform(175, 195), rng.uniform(250, 280)],
    }


def sense_times(c, targets_mV):
    """Times (ns, 1 ps resolution) at which the nominal differential reaches each target."""
    R = Ref(c)
    tg = np.linspace(0.02, 6.0, 600)
    vd = R.vd_batch(np.zeros(1), np.zeros(1), np.array([float(R.Ns)]), tg)[0]
    vr = R.VR(np.full(len(tg), float(R.No)), tg * 1e-9)
    dv = vr - vd
    return [round(float(np.interp(d * 1e-3, dv, tg)), 3) for d in targets_mV]


def accept(ref):
    reasons = []
    ps = [e["probability"] for e in ref["read_access"]] + [ref["read_upset"]["probability"]]
    for j, p in enumerate(ps):
        if not P_LO <= p <= P_HI:
            reasons.append(f"probability of event {j} = {p:.3e} outside [{P_LO:g}, {P_HI:g}]")
    for j, e in enumerate(ref["read_access"]):
        b = e["beta_star"]
        other = e["beta_best_outlier"] if e["family_k"] == 0 else e["beta_no_outlier"]
        if other is not None and other < b * (1 + ISOLATION):
            reasons.append(f"read_access[{j}]: second local minimum {other:.4f} within 1 % of {b:.4f}")
    return reasons


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ver = os.path.join(here, "..", "verification")
    rng = np.random.default_rng(SEED)
    accepted = []
    cand = 0
    while len(accepted) < 4:
        cand += 1
        c = draw(rng)
        targets = c.pop("_targets_mV")
        c["sense_times_ns"] = sense_times(c, targets)
        R = Ref(c)
        # coarse screen (Gauss-Legendre order 4, 13 nodes) with a factor-2 allowance; the full-accuracy values are
        # checked again in accept()
        ps = access_probability(R, order=4, nnodes=13) + [upset_probability(R)]
        bad = [f"probability of event {j} = {p:.3e} outside [{P_LO:g}, {P_HI:g}]" for j, p in enumerate(ps)
               if not P_LO / 2 <= p <= 2 * P_HI]
        if bad:
            print(f"candidate {cand}: rejected: " + "; ".join(bad), flush=True)
            continue
        ref = reference_for_case(c, shares=True)
        reasons = accept(ref)
        if reasons:
            print(f"candidate {cand}: rejected: " + "; ".join(reasons), flush=True)
            continue
        print(f"candidate {cand}: accepted", flush=True)
        accepted.append((c, ref, targets))
    names = ["col_pub_01", "col_lot_01", "col_lot_02", "col_lot_03"]
    cases = {n: a[0] for n, a in zip(names, accepted)}
    public = {"columns": {"col_pub_01": cases["col_pub_01"]}}
    held = {"columns": {n: cases[n] for n in names[1:]}}
    truth = {"seed": SEED, "cases": {n: {"nominal_differential_targets_mV": a[2], "reference": a[1]} for n, a in zip(names, accepted)}}
    json.dump(public, open(os.path.join(ver, "public.json"), "w"), indent=1)
    json.dump(held, open(os.path.join(ver, "heldout.json"), "w"), indent=1)
    json.dump(truth, open(os.path.join(ver, "truth.json"), "w"), indent=1)
    env = os.path.join(here, "..", "..", "environment", "data", "sram_column_records.json")
    if os.path.isdir(os.path.dirname(env)):
        json.dump(public, open(env, "w"), indent=1)


if __name__ == "__main__":
    main()
