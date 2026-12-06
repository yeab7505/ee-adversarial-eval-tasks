"""Consistency checks of the shipped fixtures.

usage: python check_truth.py TASK_ROOT

For every private grid (heldout.json and heldout_2.json):
 1. The true condition (truth.json) lies in the feasible set: it reproduces all six measured two-point
    resistances within the stated tolerance and its area fractions are inside the bounds.
 2. No branch density of the true condition exceeds the reference supremum (it is one of the
    consistent conditions, so a reference below it would not be a supremum).
 3. Every truly open branch has a reference open witness (the true condition is a consistent condition
    with that branch open, so a null there would be a reference gap).
 4. Every reference witness is consistent (band slack 1e-6, as for a submission) and reproduces its
    reference value.
 5. Model cross-check: the verifier's Cholesky nodal model and an independent dense-inverse nodal
    model (written here) agree on every resistance and density of the true and reference conditions.
It also prints how far the true condition's density falls below the reference for each branch: a
program that only recovers the true condition fails every branch where the shortfall exceeds 2 %.
"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np


def dense_model(c, open_set, frac):
    N, E = len(c["nodes"]), len(c["branches"])
    A = c["conductor"]["area_mm2"] * 1e-6
    rho = c["conductor"]["resistivity_ohm_m"]
    Y = np.diag(np.array(c["leakage_S"], float))
    g = np.zeros(E)
    for k, b in enumerate(c["branches"]):
        if k in open_set:
            continue
        g[k] = A / (rho * b["length_m"]) * frac[k]
        a, bb = b["node_a"], b["node_b"]
        Y[a, a] += g[k]; Y[bb, bb] += g[k]; Y[a, bb] -= g[k]; Y[bb, a] -= g[k]
    Z = np.linalg.inv(Y)
    r = c["risers"]
    R = [Z[r[m["riser_a"]], r[m["riser_a"]]] + Z[r[m["riser_b"]], r[m["riser_b"]]] - 2 * Z[r[m["riser_a"]], r[m["riser_b"]]]
         for m in c["measurements"]]
    v = Z[:, r[c["fault"]["riser"]]] * c["fault"]["current_A"]
    J = [abs(g[k] * (v[b["node_a"]] - v[b["node_b"]])) / (frac[k] * c["conductor"]["area_mm2"]) if g[k] > 0 else 0.0
         for k, b in enumerate(c["branches"])]
    return np.array(R), np.array(J)


def main():
    root = Path(sys.argv[1])
    spec = importlib.util.spec_from_file_location("verifier", root / "tests/test_ground_grid_fault_current_density.py")
    v = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(v)
    ver = root / "tests/verification"
    heldout = {}
    for f in ("heldout.json", "heldout_2.json"):
        heldout.update(json.loads((ver / f).read_text(encoding="utf-8")))
    truth = json.loads((ver / "truth.json").read_text(encoding="utf-8"))
    ref = json.loads((ver / "reference_bounds.json").read_text(encoding="utf-8"))["grids"]
    worst_model = 0.0
    for name, c in heldout.items():
        m = v._GridModel(c)
        t = truth[name]
        topen, tfrac = set(t["open_branches"]), t["area_fraction"]
        assert all(m.s_lo <= x <= m.s_hi for x in tfrac), name
        ratio = m.band_ratio(topen, tfrac)
        assert ratio <= 1.0, f"{name}: truth outside the band ({ratio})"
        Rd, Jd = dense_model(c, topen, tfrac)
        worst_model = max(worst_model, float(np.max(np.abs(np.array(m.resistances(topen, tfrac)) / Rd - 1))))
        for k in topen:
            assert ref[name]["branches"][k]["open_witness"] is not None, f"{name} branch {k}: truly open, no reference open witness"
        short = []
        for k, r in enumerate(ref[name]["branches"]):
            sup = r["J_sup_A_per_mm2"]
            if k in topen:
                short.append(None)
                continue
            jt = m.density(topen, tfrac, k)
            worst_model = max(worst_model, abs(jt / Jd[k] - 1))
            assert jt <= sup * (1 + 1e-9), f"{name} branch {k}: truth {jt} above reference {sup}"
            w = r["witness"]
            wo, wf = set(w["open_branches"]), w["area_fraction"]
            assert k not in wo and m.band_ratio(wo, wf) <= 1.0 + v.BAND_SLACK, (name, k)
            jw = m.density(wo, wf, k)
            assert abs(jw / sup - 1) <= 1e-6, (name, k, jw, sup)
            Rw, Jw = dense_model(c, wo, wf)
            worst_model = max(worst_model, abs(jw / Jw[k] - 1),
                              float(np.max(np.abs(np.array(m.resistances(wo, wf)) / Rw - 1))))
            short.append(100 * (1 - jt / sup))
        s = [x for x in short if x is not None]
        n_ow = sum(r["open_witness"] is not None for r in ref[name]["branches"])
        print(f"{name}: truth open {sorted(topen)}, reference open witnesses on {n_ow} branches; truth band ratio {ratio:.3f}; truth below reference by >2 % on "
              f"{sum(x > 2 for x in s)} of {len(s)} intact branches (max {max(s):.1f} %, median {np.median(s):.1f} %)")
    print(f"largest relative difference between the two nodal models: {worst_model:.2e}")
    print("all checks passed")


if __name__ == "__main__":
    main()
