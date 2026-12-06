"""Checks of the shipped private data against the true systems (authoring provenance).

For each private system:
  1. The true coefficients lie in S: largest and RMS normalised error of the probing response (these
     are the numbers the calibration limits refer to).
  2. Every twin recorded by generate_cases.py lies in S and its peak RoCoF of every area lies inside
     the reference interval [inf, sup] (within 1e-9).
  3. The verifier's model agrees with an independent computation: G(F) from the verifier's nodal
     solves against the modal sum of swing_core.transfer, and the verifier's peak RoCoF (matrix
     exponential of the state-space model) against the modal closed form of swing_core.rocof_peaks.
  4. Offered as every witness, the true system misses the stated number of the 20 extremes gates.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import swing_core as C  # noqa: E402
import generate_cases as GC  # noqa: E402


def main():
    root = HERE.parents[1]
    os.environ.setdefault("TB_TESTS_ROOT", str(root / "tests"))
    sys.path.insert(0, str(root / "tests"))
    import test_interarea_rocof as V  # noqa: E402
    ver = root / "tests" / "verification"
    heldout = json.loads((ver / "heldout.json").read_text())["systems"]
    truth = json.loads((ver / "truth.json").read_text())
    ref = json.loads((ver / "reference_bounds.json").read_text())["systems"]
    for name, rec in heldout.items():
        sysv = V._System(rec)
        d = GC.draw(truth[name]["seed"])
        K = np.array(truth[name]["synchronizing_coefficient_mw_per_rad"])
        e = V._normalised_errors(K, sysv)
        print(f"{name}: truth normalised error max {e.max():.4f}, RMS {np.sqrt(np.mean(e ** 2)):.4f}")
        worst_twin, outside = 0.0, 0
        for k in truth[name]["twins_mw_per_rad"]:
            k = np.array(k)
            if not np.all((k > C.K_RANGE[0]) & (k < C.K_RANGE[1])):
                continue
            worst_twin = max(worst_twin, V._normalised_errors(k, sysv).max())
            p = C.rocof_peaks(k, d["M"], d["edges"], d["c"], d["dP"])
            for i in range(C.N_AREAS):
                if not ref[name][str(i)]["inf"] - 1e-9 <= p[i] <= ref[name][str(i)]["sup"] + 1e-9:
                    outside += 1
        print(f"  twins: largest normalised error {worst_twin:.4f}; values outside the reference intervals: {outside}")
        g_mod = C.transfer(K, d["M"], d["edges"], d["a"], d["b"], sysv.freq)
        g_ver = C.transfer_direct(K, d["M"], d["edges"], d["a"], d["b"], sysv.freq)
        p_mod = C.rocof_peaks(K, d["M"], d["edges"], d["c"], d["dP"])
        p_ver = V._rocof_peaks(K, sysv)
        print(f"  model cross-check: response {np.max(np.abs(g_mod - g_ver) / np.abs(g_ver)):.2e} (relative), "
              f"RoCoF peaks {np.max(np.abs(p_mod - p_ver) / p_ver):.2e} (relative)")
        missed = 0
        for i in range(C.N_AREAS):
            inf, sup = ref[name][str(i)]["inf"], ref[name][str(i)]["sup"]
            width = V.BOUND_WIDTH_FRACTION * (sup - inf)
            if p_ver[i] < sup - max(min(V.EXTREME_REL_TOL * sup, width), V.EXTREME_ABS_FLOOR):
                missed += 1
            if p_ver[i] > inf + max(min(V.EXTREME_REL_TOL * inf, width), V.EXTREME_ABS_FLOOR):
                missed += 1
        print(f"  true system as every witness misses {missed} of 20 extremes gates")


if __name__ == "__main__":
    main()
