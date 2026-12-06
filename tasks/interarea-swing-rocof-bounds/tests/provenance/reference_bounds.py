"""Reference extremes of the peak RoCoF of every area over the feasible set S (authoring provenance).

Independent of solution/solve.py: nothing is imported from it and no seed is shared with it.

For each private system:
  1. The exact twins of the true system are enumerated again, from the true modal data, with
     SECOND_STARTS random starts of swing_core.Census drawn with seeds different from
     generate_cases.py. The union with the twins recorded by generate_cases.py (truth.json) is used;
     the number of twins the second census adds, and whether any of them changes an extreme, is
     printed.
  2. Every twin inside the stated coefficient range has the true G(F) at every frequency, so it lies
     in S with the true system's error margin. For every area and both sides, every twin whose
     peak RoCoF is within PUSH_WINDOW of the best twin value is pushed further inside its part by
     sequential LP over log K (each error disc replaced by its inscribed 32-gon, exact check of every
     step at 0.9995 of the bound). The best pushed value is the reference extreme.
  3. Every reference witness is recomputed with the verifier's own functions
     (tests/test_interarea_rocof.py): its largest normalised error must be at most 1 and its peak
     must agree with the value found here within 0.01 %.

Usage: python3 reference_bounds.py [NAME ...]   (all private systems by default; with names, only
those are recomputed and the others kept). Writes tests/verification/reference_bounds.json:
  {"systems": {name: {"<area>": {"inf", "sup", "inf_witness", "sup_witness"}}}, "twins": {...}}
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import generate_cases as GC  # noqa: E402
import swing_core as C  # noqa: E402

SECOND_STARTS = 400000
PUSH_WINDOW = 0.05
REF_SEED_OFFSET = 7919


def verifier_module(root):
    os.environ.setdefault("TB_TESTS_ROOT", str(root / "tests"))
    sys.path.insert(0, str(root / "tests"))
    import test_interarea_rocof as V  # noqa: E402
    return V


def second_census(d, known):
    cen = C.Census(d["M"], d["edges"], d["a"], d["b"])
    t = cen.feats(d["K"] / C.K_REF)
    rng = np.random.default_rng(d["seed"] + REF_SEED_OFFSET)
    zlo, zhi = np.log(C.K_TRUE[0] / C.K_REF), np.log(C.K_TRUE[1] / C.K_REF)
    sols, hits, done = [], [], 0
    while done < SECOND_STARTS:
        sols, hits = cen.run(t, GC.CENSUS_BATCH, rng, zlo, zhi, sols, hits)
        done += GC.CENSUS_BATCH
        print(f"   second census {done} starts: {len(sols)} twins", flush=True)
    found = [np.exp(s) * C.K_REF for s in sols]
    union = [np.asarray(k) for k in known]
    added = 0
    for k in found:
        if not any(np.max(np.abs(np.log(k / u))) < 1e-5 for u in union):
            union.append(k)
            added += 1
    return union, added, done


def main():
    root = HERE.parents[1]
    ver = root / "tests" / "verification"
    heldout = json.loads((ver / "heldout.json").read_text())["systems"]
    truth = json.loads((ver / "truth.json").read_text())
    V = verifier_module(root)
    path = ver / "reference_bounds.json"
    only = sys.argv[1:]
    old = json.loads(path.read_text()) if (only and path.exists()) else {"systems": {}, "twins": {}}
    out, stats = old["systems"], old["twins"]
    for name, rec in heldout.items():
        if only and name not in only:
            continue
        d = GC.draw(truth[name]["seed"])
        meas = np.array([complex(x, y) for x, y in rec["probing"]["response_mhz_per_mw"]])
        print(name, flush=True)
        twins, _, starts = second_census(d, truth[name]["twins_mw_per_rad"])
        lo, hi = C.K_RANGE
        first = sum(1 for k in truth[name]["twins_mw_per_rad"] if np.all((np.array(k) > lo) & (np.array(k) < hi)))
        twins = [k for k in twins if np.all((k > lo) & (k < hi))]
        added = len(twins) - first
        print(f"  {len(twins)} twins in range ({added} added by the second census, {starts} starts)", flush=True)
        args = (d["M"], d["edges"], d["c"], d["dP"])
        P = np.array([C.rocof_peaks(k, *args) for k in twins])
        sysv = V._System(rec)
        res = {}
        for i in range(C.N_AREAS):
            entry = {}
            for side, sign in (("inf", -1), ("sup", 1)):
                vals = sign * P[:, i]
                top = vals.max()
                cand = np.where(vals >= top - PUSH_WINDOW * abs(top))[0]
                best_v, best_k = -np.inf, None
                for q in cand:
                    quant = (lambda K, i=i: C.rocof_peaks(K, *args)[i])
                    k, v, ok = C.push(twins[q], d["M"], d["edges"], d["a"], d["b"], meas, quant, sign)
                    if ok and sign * v > best_v:
                        best_v, best_k = sign * v, k
                value = sign * best_v
                err = V._normalised_errors(best_k, sysv).max()
                check = V._rocof_peaks(best_k, sysv)[i]
                assert err <= 1.0, f"{name} area {i} {side}: witness error {err}"
                assert abs(check - value) <= 1e-4 * value, f"{name} area {i} {side}: {check} vs {value}"
                entry[side] = float(value)
                entry[side + "_witness"] = [float(v) for v in best_k]
            print(f"  area {i}: [{entry['inf']:.5f}, {entry['sup']:.5f}] Hz/s", flush=True)
            res[str(i)] = entry
        out[name] = res
        stats[name] = {"twins_in_range": len(twins), "added_by_second_census": added, "second_census_starts": starts}
        if path.exists():                      # merge with results written meanwhile
            cur = json.loads(path.read_text())
            cur["systems"][name], cur["twins"][name] = out[name], stats[name]
            out, stats = cur["systems"], cur["twins"]
        path.write_text(json.dumps({"systems": out, "twins": stats}, indent=1))
    print("written", path)


if __name__ == "__main__":
    main()
