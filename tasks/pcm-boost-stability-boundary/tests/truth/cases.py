#!/usr/bin/env python3
"""Define the finalized 2 public example cases (ex01, ex02) and 12 hardened hidden cases (h01..h12)."""

from __future__ import annotations

import copy
import math
from typing import Any

from oracle import FastPCMModel, solve_sweep_fast


def make_cases() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Return the 2 public example configurations and 12 hidden evaluation configurations."""
    base = {
        "case_id": "base",
        "f_s": 250000.0,
        "L": 15e-6,
        "r_L": 0.024,
        "r_ds": 0.016,
        "V_D": 0.48,
        "r_D": 0.022,
        "C": 100e-6,
        "r_C": 0.042,
        "R_load": 25.0,
        "V_in": 12.0,
        "R_i": 0.12,
        "t_b": 160e-9,
        "t_d": 75e-9,
        "D_max": 0.88,
        "ramp": {"shape": "exponential", "V_rpk": 0.45, "tau_r": 2.2e-6},
        "beta": 2.41 / 36.0,
        "V_ref": 2.5,
        "comp": {"omega_i": 28000.0, "omega_z": 6000.0, "omega_p": 150000.0},
        "sweep": {"parameter": "V_in", "start": 12.0, "end": 6.5},
        "start_pattern": "CCM",
    }

    def cfg_of(cid: str, **kw: Any) -> dict[str, Any]:
        """Clone the base converter configuration and apply per-case overrides."""
        c = copy.deepcopy(base)
        c["case_id"] = cid
        for k, v in kw.items():
            if isinstance(v, dict) and k in c and isinstance(c[k], dict):
                c[k].update(v)
            else:
                c[k] = v
        return c

    # 2 Public examples: easy-type smooth period-doubling (no border nearby, loss direction)
    ex01 = cfg_of(
        "ex01",
        ramp={"shape": "exponential", "V_rpk": 0.48, "tau_r": 2.4e-6},
        sweep={"parameter": "V_rpk", "start": 0.48, "end": 0.15},
    )
    ex02 = cfg_of(
        "ex02",
        ramp={"shape": "exponential", "V_rpk": 0.46, "tau_r": 2.2e-6},
        sweep={"parameter": "V_in", "start": 12.0, "end": 7.5},
    )

    T_150 = 1.0 / 150000.0

    # 12 Hidden cases (h01..h12):
    # h01 (Lever H3 earliest-crossing comparator hump): R_load up | CCM, unstable at start | gain, neimark_sacker
    h01 = {
        "case_id": "h01",
        "f_s": 150000.0,
        "L": 47e-6,
        "r_L": 0.040,
        "r_ds": 0.030,
        "V_D": 0.60,
        "r_D": 0.030,
        "C": 47e-6,
        "r_C": 0.060,
        "R_load": 18.0,
        "V_in": 20.0,
        "R_i": 0.05,
        "t_b": 80e-9,
        "t_d": 30e-9,
        "D_max": 0.94,
        "ramp": {"shape": "exponential", "V_rpk": 0.20, "tau_r": 0.30 * T_150},
        "beta": 2.5 / 36.0,
        "V_ref": 2.5,
        "comp": {"omega_i": 60000.0, "omega_z": 4000.0, "omega_p": 200000.0},
        "sweep": {"parameter": "R_load", "start": 18.0, "end": 70.0},
        "start_pattern": "CCM",
    }

    # h02 (Lever H2a #1 smooth narrow PD instability window, width 0.484% of span): R_load up | CCM | loss, period_doubling
    h02 = {
        "case_id": "h02",
        "f_s": 150000.0,
        "L": 16.24e-6,
        "r_L": 0.040,
        "r_ds": 0.030,
        "V_D": 0.60,
        "r_D": 0.030,
        "C": 550.635e-6,
        "r_C": 0.060,
        "R_load": 18.0,
        "V_in": 13.487176,
        "R_i": 0.05,
        "t_b": 80e-9,
        "t_d": 150e-9,
        "D_max": 0.94,
        "ramp": {"shape": "exponential", "V_rpk": 0.30, "tau_r": 0.30 * T_150},
        "beta": 2.5 / 36.0,
        "V_ref": 2.5,
        "comp": {"omega_i": 70000.0, "omega_z": 4000.0, "omega_p": 200000.0},
        "sweep": {"parameter": "R_load", "start": 18.0, "end": 350.0},
        "start_pattern": "CCM",
    }

    # h03: V_rpk up (large ramp) | CCM | loss, neimark_sacker (slow-scale)
    h03 = cfg_of(
        "h03",
        L=33e-6, C=47e-6, r_C=0.020, R_load=20.0, V_in=10.5, R_i=0.08,
        ramp={"shape": "exponential", "V_rpk": 0.35, "tau_r": 2.2e-6},
        comp={"omega_i": 44000.0, "omega_z": 5000.0, "omega_p": 160000.0},
        sweep={"parameter": "V_rpk", "start": 0.35, "end": 0.95},
    )

    # h04: V_in down (cold crank) | CCM | loss, period_doubling, with max_duty border 2-5% further along
    h04 = cfg_of(
        "h04",
        L=12e-6, r_L=0.030, r_ds=0.022, r_D=0.025, C=68e-6, r_C=0.045, R_load=22.0,
        R_i=0.10, t_b=180e-9, t_d=80e-9, D_max=0.85,
        ramp={"shape": "exponential", "V_rpk": 0.742, "tau_r": 2.2e-6},
        beta=2.40 / 36.0,
        comp={"omega_i": 36000.0, "omega_z": 7000.0, "omega_p": 160000.0},
        sweep={"parameter": "V_in", "start": 12.0, "end": 5.70},
    )

    # h05: V_in down | CCM | gain, border_collision/max_duty
    h05 = cfg_of(
        "h05",
        L=12e-6, r_L=0.030, r_ds=0.022, r_D=0.025, C=68e-6, r_C=0.045, R_load=22.0,
        V_in=6.60, R_i=0.10, t_b=180e-9, t_d=80e-9, D_max=0.85,
        ramp={"shape": "exponential", "V_rpk": 0.65, "tau_r": 2.2e-6},
        beta=2.40 / 36.0,
        comp={"omega_i": 36000.0, "omega_z": 7000.0, "omega_p": 160000.0},
        sweep={"parameter": "V_in", "start": 6.60, "end": 5.70},
    )

    # h06: V_in down, heavy load | CCM | loss, neimark_sacker
    h06 = cfg_of(
        "h06",
        L=22e-6, C=47e-6, r_C=0.025, R_load=20.0, V_in=12.0, R_i=0.08,
        ramp={"shape": "exponential", "V_rpk": 0.55, "tau_r": 2.2e-6},
        comp={"omega_i": 48000.0, "omega_z": 5000.0, "omega_p": 160000.0},
        sweep={"parameter": "V_in", "start": 12.0, "end": 6.2},
    )

    # h07: R_load up (lighter) | CCM, unstable at start | gain, border_collision/dcm
    h07 = cfg_of(
        "h07",
        L=22e-6, r_L=0.028, r_ds=0.018, r_D=0.024, C=100e-6, r_C=0.040, R_load=30.0, V_in=12.0, R_i=0.12,
        ramp={"shape": "exponential", "V_rpk": 0.16, "tau_r": 1.6e-6},
        comp={"omega_i": 28000.0, "omega_z": 6000.0, "omega_p": 150000.0},
        sweep={"parameter": "R_load", "start": 30.0, "end": 190.0},
    )

    # h08: R_load down (heavier) | DCM | loss, border_collision/dcm
    h08 = cfg_of(
        "h08",
        L=22e-6, C=100e-6, r_C=0.040, R_load=200.0, V_in=12.0, R_i=0.12,
        ramp={"shape": "exponential", "V_rpk": 0.21, "tau_r": 1.6e-6},
        comp={"omega_i": 28000.0, "omega_z": 6000.0, "omega_p": 150000.0},
        sweep={"parameter": "R_load", "start": 200.0, "end": 35.0},
        start_pattern="DCM",
    )

    # h09: V_in up (high line) | CCM | gain, border_collision/min_on
    h09 = cfg_of(
        "h09",
        L=12e-6, C=47e-6, r_C=0.015, R_load=22.0, V_in=32.2,
        R_i=0.05, t_b=300e-9, t_d=120e-9, D_max=0.88,
        ramp={"shape": "exponential", "V_rpk": 0.95, "tau_r": 1.2e-6},
        beta=2.40 / 36.0,
        comp={"omega_i": 68000.0, "omega_z": 6200.0, "omega_p": 150000.0},
        sweep={"parameter": "V_in", "start": 32.2, "end": 33.92},
    )

    # h10: V_in down, robust design | CCM | null (with max_duty clamping before PD)
    h10 = cfg_of(
        "h10",
        L=12e-6, r_L=0.030, r_ds=0.022, r_D=0.025, C=68e-6, r_C=0.045, R_load=22.0,
        V_in=12.0, R_i=0.10, t_b=180e-9, t_d=80e-9, D_max=0.85,
        ramp={"shape": "exponential", "V_rpk": 0.768, "tau_r": 2.2e-6},
        beta=2.40 / 36.0,
        comp={"omega_i": 36000.0, "omega_z": 7000.0, "omega_p": 160000.0},
        sweep={"parameter": "V_in", "start": 12.0, "end": 5.70},
    )

    # h11 (Lever H2a #2 smooth narrow PD instability window, width 0.210% of span, defeats BLIND_NGRID=400): R_load down | DCM | loss, period_doubling
    h11 = {
        "case_id": "h11",
        "f_s": 150000.0,
        "L": 26.60e-6,
        "r_L": 0.040,
        "r_ds": 0.030,
        "V_D": 0.60,
        "r_D": 0.030,
        "C": 571.348e-6,
        "r_C": 0.060,
        "R_load": 350.0,
        "V_in": 13.869134,
        "R_i": 0.05,
        "t_b": 80e-9,
        "t_d": 150e-9,
        "D_max": 0.94,
        "ramp": {"shape": "exponential", "V_rpk": 0.1758, "tau_r": 0.30 * T_150},
        "beta": 2.5 / 36.0,
        "V_ref": 2.5,
        "comp": {"omega_i": 70000.0, "omega_z": 4000.0, "omega_p": 200000.0},
        "sweep": {"parameter": "R_load", "start": 350.0, "end": 18.0},
        "start_pattern": "DCM",
    }

    # h12: R_load down | DCM | DCM->CCM entry without stability change, followed later by smooth neimark_sacker
    h12 = cfg_of(
        "h12",
        L=22e-6, C=47e-6, r_C=0.025, R_load=340.0, V_in=8.0, R_i=0.08,
        ramp={"shape": "exponential", "V_rpk": 0.55, "tau_r": 2.2e-6},
        comp={"omega_i": 58000.0, "omega_z": 5000.0, "omega_p": 160000.0},
        sweep={"parameter": "R_load", "start": 340.0, "end": 18.0},
        start_pattern="DCM",
    )

    return [ex01, ex02], [h01, h02, h03, h04, h05, h06, h07, h08, h09, h10, h11, h12]


if __name__ == "__main__":
    exs, hids = make_cases()
    for c in exs + hids:
        res = solve_sweep_fast(c, n_grid=240, include_diagnostics=True)
        fc = res["first_stability_change"]
        so = res["start_orbit"]
        s_rho = max(math.hypot(r, i) for r, i in so["multipliers"])
        tr = res["_trace"]
        vc_min, vc_max = min(tr["v_c"]), max(tr["v_c"])
        print(
            f"{c['case_id']:4s} ({c['sweep']['parameter']:6s} {c['sweep']['start']}->{c['sweep']['end']}, start={so['pattern']} rho={s_rho:.4f}): "
            f"fc={fc['mechanism'] if fc else 'null'}/{fc['border'] if fc else 'None'} ({fc['direction'] if fc else '-'}) "
            f"@ {fc['parameter_value'] if fc else -1:.5f} | borders={[(b, round(p,4), round(rb,4), round(ra,4)) for b,p,rb,ra in res['borders']]} | vc=[{vc_min:.2f}, {vc_max:.2f}]"
        )
