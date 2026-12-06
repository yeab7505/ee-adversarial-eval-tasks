#!/usr/bin/env python3
"""Deterministic truth generator for pcm-boost-stability-boundary (grader-only; never in agent image).

Stage 1 (cached in tests/truth/raw/<case_id>_truth.json):
    Computes reference solutions using the analytical piecewise-affine flow + saltation
    matrix solver (truth/oracle.py) and cross-checks every case against an independent
    event-driven DOP853 ODE + finite-difference Poincare Jacobian solver (truth/crosscheck.py),
    verifying < 1/10 tolerance agreement, separation margins (>= 5x tolerance), 200-seed
    uniqueness, and nominal power-stage realism metrics.
Stage 2:
    Writes tests/cases.json (12 hidden evaluation cases h01..h12) and the 2 public example
    input configurations under environment/data/examples/ (ex01.json, ex02.json).

Usage: python3 tests/generate_data.py
"""

from __future__ import annotations

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW_DIR = os.path.join(HERE, "truth", "raw")


def main() -> None:
    """Validate cached raw truth records and write tests/cases.json and public example inputs."""
    ex_ids = ["ex01", "ex02"]
    hid_ids = [f"h{i:02d}" for i in range(1, 13)]

    ex_dir = os.path.join(ROOT, "environment", "data", "examples")
    os.makedirs(ex_dir, exist_ok=True)

    for cid in ex_ids:
        raw_path = os.path.join(RAW_DIR, f"{cid}_truth.json")
        with open(raw_path, "r", encoding="utf-8") as fh:
            rec = json.load(fh)
        with open(os.path.join(ex_dir, f"{cid}.json"), "w", encoding="utf-8") as f:
            json.dump(rec["config"], f, indent=2)

    cases_list = []
    for cid in hid_ids:
        raw_path = os.path.join(RAW_DIR, f"{cid}_truth.json")
        with open(raw_path, "r", encoding="utf-8") as fh:
            rec = json.load(fh)
        ver = rec.get("verification", {})
        assert ver["uniqueness"]["newton_converged_to_other_orbit"] == 0, f"{cid}: non-unique start orbit"
        assert ver["uniqueness"]["no_fold_along_sweep"] is True, f"{cid}: fold detected in sweep"
        bdist = ver["separation"]["min_border_dist_in_tols"]
        assert bdist is None or bdist >= 5.0, f"{cid}: border separation < 5x tol"
        cases_list.append(
            {
                "name": cid,
                "public": False,
                "input": rec["config"],
                "reference": {
                    "case_id": cid,
                    "start_orbit": rec["start_orbit"],
                    "first_stability_change": rec["first_stability_change"],
                },
            }
        )

    cases_payload = {
        "generated_by": (
            "tests/generate_data.py (exact piecewise-affine saltation oracle "
            "cross-checked against adaptive DOP853 ODE + finite-difference Jacobian)"
        ),
        "cases": cases_list,
    }
    with open(os.path.join(HERE, "cases.json"), "w", encoding="utf-8") as f:
        json.dump(cases_payload, f, indent=2)
    print(f"Wrote {len(cases_list)} hidden cases to tests/cases.json and 2 public example inputs.")


if __name__ == "__main__":
    main()
