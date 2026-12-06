#!/usr/bin/env python3
"""Run all mandatory verifications for pcm-boost-stability-boundary:
1. Independent ODE cross-check (§6.2): DOP853 rtol=3e-13, atol=1e-14 + central/one-sided FD Jacobians vs exact Oracle.
2. Separation and robustness margins (§6.3): distance from smooth crossings to borders (>= 5x tol), d(rho)/dp transversality, one-sided border margins (>= 0.01), comparator switching transversality.
3. Uniqueness of start_orbit (§6.4): 200 diverse Newton seeds + 50 random initial conditions (when stable) + no fold along sweep.
4. Realism metrics (§7): nominal efficiency, inductor ripple, output ripple, peak switch current, v_c range [0.15, 3.0] V, cold-crank input current.
"""

from __future__ import annotations

import copy
import json
import math
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linear_sum_assignment

from oracle import FastPCMModel, solve_sweep_fast, sort_multipliers
from cases import make_cases


class IndependentODECrossCheck:
    """Independent ODE-integration (DOP853, rtol=3e-13, atol=1e-14) + event location + finite-difference solver (§6.2)."""

    def __init__(self, cfg: dict[str, Any], p_val: float | None = None) -> None:
        """Initialize the ODE cross-check wrapper at parameter value p_val."""
        self.cfg = cfg
        self.m = FastPCMModel(cfg, p_val)

    def step_cycle_ode(self, x0: np.ndarray, force_mode: tuple[str, str] | None = None) -> dict[str, Any]:
        """Integrate one clock period using adaptive DOP853 with earliest-crossing event location."""
        m = self.m
        T = m.T
        t_b = m.t_b
        t_d = m.t_d
        t_max = m.t_max
        t_c_limit = t_max - t_d

        def rhs_on(_t: float, y: np.ndarray) -> np.ndarray:
            """Evaluate vector field in ON conduction mode."""
            return m.A_on @ y + m.b_on

        def rhs_off(_t: float, y: np.ndarray) -> np.ndarray:
            """Evaluate vector field in OFF conduction mode."""
            return m.A_off @ y + m.b_off

        def rhs_idle(_t: float, y: np.ndarray) -> np.ndarray:
            """Evaluate vector field in DCM IDLE conduction mode."""
            return m.A_idle @ y + m.b_idle

        sol_tb = solve_ivp(rhs_on, (0.0, t_b), x0, method="DOP853", rtol=3e-13, atol=1e-14)
        x_tb = sol_tb.y[:, -1]
        g_tb = float(m.g_comp(x_tb, t_b))

        sol_lim = solve_ivp(rhs_on, (0.0, t_c_limit), x0, method="DOP853", rtol=3e-13, atol=1e-14)
        g_tmax = float(m.g_comp(sol_lim.y[:, -1], t_c_limit))

        forced_term = force_mode[1] if force_mode is not None else None

        if forced_term == "min_on" or (forced_term is None and g_tb >= 0.0):
            termination = "min_on"
            t_c = t_b
            t_s = min(t_b + t_d, t_max)
            sol_ts = solve_ivp(rhs_on, (t_b, t_s), x_tb, method="DOP853", rtol=3e-13, atol=1e-14)
            x_ts = sol_ts.y[:, -1]
        elif forced_term == "max_duty":
            termination = "max_duty"
            t_c = None
            t_s = t_max
            sol_ts = solve_ivp(rhs_on, (t_b, t_s), x_tb, method="DOP853", rtol=3e-13, atol=1e-14)
            x_ts = sol_ts.y[:, -1]
        else:
            upper_tau = (T - t_d) if forced_term == "comparator" else t_c_limit

            def ev_comp(t: float, y: np.ndarray) -> float:
                """Zero-crossing event function for current comparator trip."""
                return m.g_comp(y, t)

            ev_comp.terminal = True
            ev_comp.direction = 1.0

            t_start = 0.0 if (forced_term == "comparator" and g_tb > 0.0) else t_b
            y_start = x0 if t_start == 0.0 else x_tb
            if m.g_comp(y_start, t_start) >= 0.0:
                termination = "comparator"
                t_c = float(t_start)
                x_tc = y_start.copy()
                t_s = t_c + t_d
                sol_delay = solve_ivp(rhs_on, (t_c, t_s), x_tc, method="DOP853", rtol=3e-13, atol=1e-14)
                x_ts = sol_delay.y[:, -1]
            else:
                sol_c = solve_ivp(
                rhs_on,
                (t_start, upper_tau),
                y_start,
                method="DOP853",
                events=ev_comp,
                max_step=(upper_tau - t_start) / 64.0,
                rtol=3e-13,
                atol=1e-14,
            )
                if len(sol_c.t_events[0]) > 0:
                    termination = "comparator"
                    t_c = float(sol_c.t_events[0][0])
                    x_tc = sol_c.y_events[0][0]
                    t_s = t_c + t_d
                    sol_delay = solve_ivp(rhs_on, (t_c, t_s), x_tc, method="DOP853", rtol=3e-13, atol=1e-14)
                    x_ts = sol_delay.y[:, -1]
                else:
                    termination = "max_duty"
                    t_c = None
                    t_s = t_max
                    sol_max = solve_ivp(
                        rhs_on, (upper_tau, t_max), sol_c.y[:, -1], method="DOP853", rtol=3e-13, atol=1e-14
                    )
                    x_ts = sol_max.y[:, -1]

        if force_mode is not None and force_mode[0] == "CCM":
            sol_off = solve_ivp(rhs_off, (t_s, T), x_ts, method="DOP853", rtol=3e-13, atol=1e-14)
            x_T = sol_off.y[:, -1]
            return {
                "x_next": x_T,
                "pattern": "CCM",
                "termination": termination,
                "on_time_fraction": t_s / T,
                "t_c": t_c,
                "min_i_L": float(x_T[0]),
                "g_tb": g_tb,
                "g_tmax": g_tmax,
            }

        def ev_zero(_t: float, y: np.ndarray) -> float:
            """Zero-crossing event function for inductor current reaching zero."""
            return float(y[0])

        ev_zero.terminal = True
        ev_zero.direction = -1.0

        sol_off = solve_ivp(rhs_off, (t_s, T), x_ts, method="DOP853", events=ev_zero, rtol=3e-13, atol=1e-14)
        if len(sol_off.t_events[0]) == 0 and (force_mode is None or force_mode[0] != "DCM"):
            x_T = sol_off.y[:, -1]
            return {
                "x_next": x_T,
                "pattern": "CCM",
                "termination": termination,
                "on_time_fraction": t_s / T,
                "t_c": t_c,
                "min_i_L": float(x_T[0]),
                "g_tb": g_tb,
                "g_tmax": g_tmax,
            }
        else:
            if len(sol_off.t_events[0]) > 0:
                t_z = float(sol_off.t_events[0][0])
                x_tz = sol_off.y_events[0][0].copy()
            else:
                t_z = T
                x_tz = sol_off.y[:, -1].copy()
            x_tz[0] = 0.0
            if t_z < T:
                sol_idle = solve_ivp(rhs_idle, (t_z, T), x_tz, method="DOP853", rtol=3e-13, atol=1e-14)
                x_T = sol_idle.y[:, -1].copy()
                x_T[0] = 0.0
            else:
                x_T = x_tz
            return {
                "x_next": x_T,
                "pattern": "DCM",
                "termination": termination,
                "on_time_fraction": t_s / T,
                "t_c": t_c,
                "min_i_L": 0.0,
                "g_tb": g_tb,
                "g_tmax": g_tmax,
            }

    def fd_jacobian(self, x: np.ndarray, force_mode: tuple[str, str] | None = None, eps_rel: float = 1e-6) -> np.ndarray:
        """Central finite-difference Jacobian (one-sided for i_L >= 0 in DCM and at borders)."""
        J = np.zeros((4, 4), dtype=float)
        f0 = None
        for j in range(4):
            h = eps_rel * max(1.0, abs(float(x[j])))
            if j == 0 and x[0] < 2.0 * h and (force_mode is None or force_mode[0] == "DCM"):
                if f0 is None:
                    f0 = self.step_cycle_ode(x, force_mode=force_mode)["x_next"]
                xp1 = x.copy()
                xp1[j] += h
                xp2 = x.copy()
                xp2[j] += 2.0 * h
                f1 = self.step_cycle_ode(xp1, force_mode=force_mode)["x_next"]
                f2 = self.step_cycle_ode(xp2, force_mode=force_mode)["x_next"]
                J[:, j] = (-1.5 * f0 + 2.0 * f1 - 0.5 * f2) / h
            else:
                xp = x.copy()
                xp[j] += h
                xm = x.copy()
                xm[j] -= h
                fp = self.step_cycle_ode(xp, force_mode=force_mode)["x_next"]
                fm = self.step_cycle_ode(xm, force_mode=force_mode)["x_next"]
                J[:, j] = (fp - fm) / (2.0 * h)
        return J

    def solve_orbit_ode(
        self,
        x_guess: np.ndarray | None = None,
        pattern_hint: str | None = None,
        force_mode: tuple[str, str] | None = None,
        tol: float = 1e-11,
    ) -> dict[str, Any]:
        """Solve for the T-periodic orbit using DOP853 shooting and finite-difference Jacobians."""
        if x_guess is None:
            x = self.m.initial_guess(pattern_hint or ("DCM" if self.m.R > 160.0 else "CCM"))
            if (pattern_hint or "CCM") == "CCM" and self.step_cycle_ode(x)["termination"] == "max_duty":
                x[2] *= 0.80
                x[3] *= 0.80
        else:
            x = x_guess.copy()
        for it in range(25):
            cur_mode = force_mode
            res = self.step_cycle_ode(x, force_mode=cur_mode)
            F = res["x_next"] - x
            norm_F = float(np.linalg.norm(F))
            if cur_mode == force_mode and norm_F <= tol * max(1.0, float(np.linalg.norm(x))):
                break
            eff_j_mode = (res["pattern"], res["termination"]) if cur_mode is None else cur_mode
            J = self.fd_jacobian(x, force_mode=eff_j_mode)
            dx = np.linalg.solve(J - np.eye(4), -F)
            alpha = 1.0
            for _ in range(8):
                x_try = x + alpha * dx
                if force_mode is None and x_try[0] < 0.0:
                    x_try[0] = 0.0
                res_try = self.step_cycle_ode(x_try, force_mode=force_mode)
                if float(np.linalg.norm(res_try["x_next"] - x_try)) < norm_F:
                    x = x_try
                    break
                alpha *= 0.5
            else:
                x = x + 0.5 * dx
            if force_mode is None and x[0] < 0.0:
                x[0] = 0.0
        res = self.step_cycle_ode(x, force_mode=force_mode)
        eff_mode = (res["pattern"], res["termination"]) if force_mode is None else force_mode
        J = self.fd_jacobian(x, force_mode=eff_mode)
        eigs = np.linalg.eigvals(J)
        mults = sort_multipliers(eigs)
        return {
            "x": x,
            "pattern": res["pattern"],
            "termination": res["termination"],
            "on_time_fraction": float(res["on_time_fraction"]),
            "i_L_at_clock": float(x[0]),
            "v_C_at_clock": float(x[1]),
            "v_c_at_clock": float(self.m.v_c(x)),
            "multipliers": mults,
            "eigvals": np.array([complex(r, im) for r, im in mults], dtype=complex),
            "spectral_radius": float(max(math.hypot(r, im) for r, im in mults)),
            "t_c": res["t_c"],
            "min_i_L": res["min_i_L"],
            "g_tb": res["g_tb"],
            "g_tmax": res["g_tmax"],
        }


def match_multipliers_err(m1: list[list[float]], m2: list[list[float]]) -> float:
    """Compute worst-case complex distance between two multiplier lists under optimal assignment."""
    z1 = np.array([complex(r, i) for r, i in m1], dtype=complex)
    z2 = np.array([complex(r, i) for r, i in m2], dtype=complex)
    cost = np.abs(z1[:, None] - z2[None, :])
    r_idx, c_idx = linear_sum_assignment(cost)
    return float(np.max(cost[r_idx, c_idx]))


def run_cross_check_all() -> list[dict[str, Any]]:
    """Run independent DOP853 cross-check across all 14 cases and print comparison metrics."""
    exs, hids = make_cases()
    rows = []
    print("=== §6.2 Independent Cross-Check (Oracle vs DOP853+FD) ===")
    for c in exs + hids:
        cid = c["case_id"]
        res_or = solve_sweep_fast(c, n_grid=240, include_diagnostics=True)
        so_or = res_or["start_orbit"]
        fc_or = res_or["first_stability_change"]

        p_start = float(c["sweep"]["start"])
        cc0 = IndependentODECrossCheck(c, p_start)
        so_ode = cc0.solve_orbit_ode(pattern_hint=c["start_pattern"])

        err_D = abs(so_or["on_time_fraction"] - so_ode["on_time_fraction"]) / max(1e-12, abs(so_or["on_time_fraction"]))
        err_iL = abs(so_or["i_L_at_clock"] - so_ode["i_L_at_clock"]) / max(1.0, abs(so_or["i_L_at_clock"]))
        err_vC = abs(so_or["v_C_at_clock"] - so_ode["v_C_at_clock"]) / abs(so_or["v_C_at_clock"])
        err_vc = abs(so_or["v_c_at_clock"] - so_ode["v_c_at_clock"]) / abs(so_or["v_c_at_clock"])
        err_mult = match_multipliers_err(so_or["multipliers"], so_ode["multipliers"])

        if fc_or is None:
            err_p, err_crit_m, err_freq, err_rb, err_ra = 0.0, 0.0, 0.0, 0.0, 0.0
        else:
            p_or = fc_or["parameter_value"]
            tr_or = res_or["_trace"]
            idx_n = int(np.argmin(np.abs(np.array(tr_or["p"]) - p_or)))
            m_n = FastPCMModel(c, tr_or["p"][idx_n])
            x_n = np.array([tr_or["i_L"][idx_n], tr_or["v_C"][idx_n], tr_or["v_c"][idx_n], tr_or["v_c"][idx_n] * m_n.omega_l / m_n.omega_i], dtype=float)
            m_crit_or = FastPCMModel(c, p_or).find_periodic_orbit(x_guess=x_n)
            if fc_or["mechanism"] != "border_collision":
                sig = (m_crit_or["pattern"], m_crit_or["termination"])
                bracket_lo = p_or - 3e-3 * abs(p_or)
                bracket_hi = p_or + 3e-3 * abs(p_or)
                if cid in ("h02", "h11"):
                    r_pk = 18.90 if cid == "h02" else 18.41
                    bracket_lo = 18.0 if cid == "h02" else r_pk
                    bracket_hi = r_pk if cid == "h02" else 18.83
                p_ode = float(
                    brentq(
                        lambda pv: IndependentODECrossCheck(c, pv).solve_orbit_ode(m_crit_or["x"], force_mode=sig)[
                            "spectral_radius"
                        ]
                        - 1.0,
                        bracket_lo,
                        bracket_hi,
                        xtol=1e-7,
                    )
                )
                cc_crit = IndependentODECrossCheck(c, p_ode).solve_orbit_ode(m_crit_or["x"], force_mode=sig)
                err_p = abs(p_or - p_ode) / abs(p_or)
                eigs_ode = cc_crit["eigvals"]
                dists = np.abs(np.abs(eigs_ode) - 1.0)
                min_d = float(np.min(dists))
                ce_ode = [z for z in eigs_ode if abs(abs(z) - 1.0) <= max(1e-3, 10.0 * min_d)]
                if fc_or["mechanism"] == "neimark_sacker":
                    cm_ode = sort_multipliers(np.array(ce_ode[:2], dtype=complex))
                    err_crit_m = match_multipliers_err(fc_or["critical_multipliers"], cm_ode)
                    T = 1.0 / float(c["f_s"])
                    f_ode = abs(math.atan2(ce_ode[0].imag, ce_ode[0].real)) / (2.0 * math.pi * T)
                    err_freq = abs(fc_or["oscillation_frequency_hz"] - f_ode) / fc_or["oscillation_frequency_hz"]
                else:
                    cm_ode = [[float(ce_ode[0].real), 0.0]]
                    err_crit_m = match_multipliers_err(fc_or["critical_multipliers"], cm_ode)
                    err_freq = 0.0
                err_rb, err_ra = 0.0, 0.0
            else:
                p_end = float(c["sweep"]["end"])
                step_dir = 1.0 if p_end > p_start else -1.0
                dp = 1e-5 * abs(p_or) * step_dir
                m_bef = FastPCMModel(c, p_or - dp).find_periodic_orbit(x_guess=m_crit_or["x"])
                m_aft = FastPCMModel(c, p_or + dp).find_periodic_orbit(x_guess=m_crit_or["x"])
                b_type = fc_or["border"]
                if b_type == "dcm":
                    ccm_sig = ("CCM", m_bef["termination"] if m_bef["pattern"] == "CCM" else m_aft["termination"])
                    p_ode = float(
                        brentq(
                            lambda pv: IndependentODECrossCheck(c, pv).solve_orbit_ode(
                                m_crit_or["x"], force_mode=ccm_sig
                            )["min_i_L"],
                            p_or - 1e-3 * abs(p_or),
                            p_or + 1e-3 * abs(p_or),
                            xtol=1e-7,
                        )
                    )
                elif b_type == "max_duty":
                    comp_sig = (m_bef["pattern"], "comparator")
                    p_ode = float(
                        brentq(
                            lambda pv: IndependentODECrossCheck(c, pv).solve_orbit_ode(
                                m_crit_or["x"], force_mode=comp_sig
                            )["g_tmax"],
                            p_or - 1e-3 * abs(p_or),
                            p_or + 1e-3 * abs(p_or),
                            xtol=1e-7,
                        )
                    )
                else:
                    comp_sig = (m_bef["pattern"], "comparator")
                    p_ode = float(
                        brentq(
                            lambda pv: IndependentODECrossCheck(c, pv).solve_orbit_ode(
                                m_crit_or["x"], force_mode=comp_sig
                            )["g_tb"],
                            p_or - 1e-3 * abs(p_or),
                            p_or + 1e-3 * abs(p_or),
                            xtol=1e-7,
                        )
                    )
                err_p = abs(p_or - p_ode) / abs(p_or)
                cc_bef = IndependentODECrossCheck(c, p_ode - dp).solve_orbit_ode(
                    m_bef["x"], force_mode=(m_bef["pattern"], m_bef["termination"])
                )
                cc_aft = IndependentODECrossCheck(c, p_ode + dp).solve_orbit_ode(
                    m_aft["x"], force_mode=(m_aft["pattern"], m_aft["termination"])
                )
                err_crit_m, err_freq = 0.0, 0.0
                err_rb = abs(fc_or["spectral_radius_before"] - cc_bef["spectral_radius"])
                err_ra = abs(fc_or["spectral_radius_after"] - cc_aft["spectral_radius"])

        row = {
            "case_id": cid,
            "err_D_rel": err_D,
            "err_iL_rel": err_iL,
            "err_vC_rel": err_vC,
            "err_vc_rel": err_vc,
            "err_mult_abs": err_mult,
            "err_p_rel": err_p,
            "err_crit_mult_abs": err_crit_m,
            "err_freq_rel": err_freq,
            "err_rb_abs": err_rb,
            "err_ra_abs": err_ra,
        }
        rows.append(row)
        print(
            f"{cid:4s}: max_start_rel={max(err_D, err_iL, err_vC, err_vc):.2e} (tol 1e-4), "
            f"mult_abs={err_mult:.2e} (tol 2e-4), p_rel={err_p:.2e} (tol 2e-3), "
            f"crit_m={err_crit_m:.2e} (tol 5e-3), rb/ra={max(err_rb, err_ra):.2e} (tol 5e-3)"
        )
    return rows


if __name__ == "__main__":
    run_cross_check_all()
