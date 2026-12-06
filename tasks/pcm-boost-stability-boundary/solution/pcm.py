#!/usr/bin/env python3
"""Reference solver: periodic steady state, Floquet multipliers, and first stability boundary
of a non-ideal peak-current-mode (PCM) boost DC-DC converter.

Usage: python3 pcm.py <config.json> <output.json>
"""

from __future__ import annotations

import copy
import json
import math
import sys
from typing import Any

import numpy as np
from scipy.optimize import brentq


def sort_multipliers(eigvals: np.ndarray) -> list[list[float]]:
    """Sort eigenvalues by decreasing modulus, then decreasing real part, with +imag before -imag."""
    order = sorted(
        range(len(eigvals)),
        key=lambda i: (
            round(abs(eigvals[i]), 12),
            round(eigvals[i].real, 12),
            round(abs(eigvals[i].imag), 12),
        ),
        reverse=True,
    )
    sorted_eigs = [eigvals[i] for i in order]
    idx = 0
    while idx < len(sorted_eigs) - 1:
        a, b = sorted_eigs[idx], sorted_eigs[idx + 1]
        if abs(a.real - b.real) < 1e-9 and abs(abs(a.imag) - abs(b.imag)) < 1e-9 and abs(a.imag) > 1e-9:
            if a.imag < 0:
                sorted_eigs[idx], sorted_eigs[idx + 1] = b, a
            idx += 2
        else:
            idx += 1
    return [[float(z.real), float(z.imag)] for z in sorted_eigs]


class FastPCMModel:
    """Exact piecewise-affine hybrid dynamical model of the PCM boost converter."""

    def __init__(self, cfg: dict[str, Any], p_val: float | None = None) -> None:
        """Initialize converter and compensator parameters at optional swept value p_val."""
        self.cfg = copy.deepcopy(cfg)
        self.ramp = dict(self.cfg["ramp"])
        self.comp = dict(self.cfg["comp"])
        if p_val is not None:
            param = self.cfg["sweep"]["parameter"]
            if param == "V_rpk":
                self.ramp["V_rpk"] = float(p_val)
            else:
                self.cfg[param] = float(p_val)

        self.f_s = float(self.cfg["f_s"])
        self.T = 1.0 / self.f_s
        self.L = float(self.cfg["L"])
        self.r_L = float(self.cfg["r_L"])
        self.r_ds = float(self.cfg["r_ds"])
        self.V_D = float(self.cfg["V_D"])
        self.r_D = float(self.cfg["r_D"])
        self.C = float(self.cfg["C"])
        self.r_C = float(self.cfg["r_C"])
        self.R = float(self.cfg["R_load"])
        self.V_in = float(self.cfg["V_in"])
        self.R_i = float(self.cfg["R_i"])
        self.t_b = float(self.cfg["t_b"])
        self.t_d = float(self.cfg["t_d"])
        self.D_max = float(self.cfg["D_max"])
        self.t_max = self.D_max * self.T

        self.shape = str(self.ramp["shape"])
        self.V_rpk = float(self.ramp["V_rpk"])
        self.tau_r = float(self.ramp.get("tau_r", self.T))
        self._exp_denom = (1.0 - math.exp(-self.T / self.tau_r)) if self.shape == "exponential" else 1.0

        self.beta = float(self.cfg["beta"])
        self.V_ref = float(self.cfg["V_ref"])
        self.omega_i = float(self.comp["omega_i"])
        self.omega_z = float(self.comp["omega_z"])
        self.omega_p = float(self.comp["omega_p"])
        self.omega_l = 0.5 * self.omega_z

        self.c1 = 1.0 - self.omega_l / self.omega_z
        self.c2 = self.omega_i / self.omega_z
        self.alpha = self.R / (self.R + self.r_C)
        self.r_par = self.R * self.r_C / (self.R + self.r_C)
        self.c_v = np.array([0.0, 0.0, self.c1, self.c2], dtype=float)
        self.c_g = np.array([self.R_i, 0.0, -self.c1, -self.c2], dtype=float)

        self.A_on, self.b_on = self._build_mode("ON")
        self.A_off, self.b_off = self._build_mode("OFF")
        self.A_idle, self.b_idle = self._build_mode("IDLE")

        self._prep_on = self._prep_mode(self.A_on, self.b_on)
        self._prep_off = self._prep_mode(self.A_off, self.b_off)
        self._prep_idle = self._prep_idle_mode(self.A_idle, self.b_idle)

    def _build_mode(self, mode: str) -> tuple[np.ndarray, np.ndarray]:
        """Construct the 4x4 state matrix A and affine vector b for mode ON, OFF, or IDLE."""
        A = np.zeros((4, 4), dtype=float)
        b = np.zeros(4, dtype=float)
        inv_RC = 1.0 / ((self.R + self.r_C) * self.C)
        if mode == "ON":
            A[0, 0] = -(self.r_L + self.r_ds) / self.L
            b[0] = self.V_in / self.L
            A[1, 1] = -inv_RC
            dv_o_di, dv_o_dv = 0.0, self.alpha
        elif mode == "OFF":
            A[0, 0] = -(self.r_L + self.r_D + self.r_par) / self.L
            A[0, 1] = -self.alpha / self.L
            b[0] = (self.V_in - self.V_D) / self.L
            A[1, 0] = self.alpha / self.C
            A[1, 1] = -inv_RC
            dv_o_di, dv_o_dv = self.r_par, self.alpha
        else:
            A[1, 1] = -inv_RC
            dv_o_di, dv_o_dv = 0.0, self.alpha

        A[2, 2] = -self.omega_l
        A[2, 3] = self.omega_i
        A[3, 0] = -self.omega_p * self.beta * dv_o_di
        A[3, 1] = -self.omega_p * self.beta * dv_o_dv
        A[3, 3] = -self.omega_p
        b[3] = self.omega_p * self.V_ref
        return A, b

    @staticmethod
    def _prep_mode(A: np.ndarray, b: np.ndarray) -> dict[str, Any]:
        """Precompute equilibrium and spectral decomposition for an invertible 4x4 mode."""
        x_eq = -np.linalg.solve(A, b)
        w, V = np.linalg.eig(A)
        V_inv = np.linalg.inv(V)
        return {"A": A, "b": b, "x_eq": x_eq, "w": w, "V": V, "V_inv": V_inv}

    @staticmethod
    def _prep_idle_mode(A: np.ndarray, b: np.ndarray) -> dict[str, Any]:
        """Precompute equilibrium and spectral decomposition for the 3x3 active sub-block in DCM IDLE."""
        A3 = A[1:, 1:]
        b3 = b[1:]
        x_eq3 = -np.linalg.solve(A3, b3)
        w3, V3 = np.linalg.eig(A3)
        V3_inv = np.linalg.inv(V3)
        return {"A": A, "b": b, "x_eq3": x_eq3, "w3": w3, "V3": V3, "V3_inv": V3_inv}

    @staticmethod
    def _fast_flow(
        prep: dict[str, Any], x0: np.ndarray, dt: float, need_phi: bool = True
    ) -> tuple[np.ndarray, np.ndarray | None]:
        """Propagate state x0 over duration dt using precomputed spectral decomposition."""
        if dt <= 0.0:
            return x0.copy(), (np.eye(4, dtype=float) if need_phi else None)
        ew = np.exp(prep["w"] * dt)
        V = prep["V"]
        V_inv = prep["V_inv"]
        x_eq = prep["x_eq"]
        dx = x0 - x_eq
        if need_phi:
            Phi = ((V * ew) @ V_inv).real
            return x_eq + Phi @ dx, Phi
        x1 = x_eq + (V @ (ew * (V_inv @ dx))).real
        return x1, None

    @staticmethod
    def _fast_flow_idle(prep: dict[str, Any], x0: np.ndarray, dt: float) -> tuple[np.ndarray, np.ndarray]:
        """Propagate state x0 over duration dt in the DCM IDLE mode where i_L = 0."""
        if dt <= 0.0:
            Phi = np.eye(4, dtype=float)
            Phi[0, 0] = 0.0
            x1 = x0.copy()
            x1[0] = 0.0
            return x1, Phi
        ew3 = np.exp(prep["w3"] * dt)
        Phi3 = ((prep["V3"] * ew3) @ prep["V3_inv"]).real
        x_eq3 = prep["x_eq3"]
        x1 = np.zeros(4, dtype=float)
        x1[1:] = x_eq3 + Phi3 @ (x0[1:] - x_eq3)
        Phi = np.zeros((4, 4), dtype=float)
        Phi[1:, 1:] = Phi3
        return x1, Phi

    def v_ramp(self, tau: float) -> float:
        """Evaluate the slope-compensation ramp voltage V_ramp(tau) at local cycle time tau."""
        if self.shape == "exponential":
            return self.V_rpk * (1.0 - math.exp(-tau / self.tau_r)) / self._exp_denom
        return self.V_rpk * (tau / self.T)

    def dv_ramp(self, tau: float) -> float:
        """Evaluate the time derivative dV_ramp/dtau at local cycle time tau."""
        if self.shape == "exponential":
            return (self.V_rpk / (self.tau_r * self._exp_denom)) * math.exp(-tau / self.tau_r)
        return self.V_rpk / self.T

    def v_c(self, x: np.ndarray) -> float:
        """Return the continuous Type-II compensator output voltage v_c for state vector x."""
        return float(self.c1 * x[2] + self.c2 * x[3])

    def g_comp(self, x: np.ndarray, tau: float) -> float:
        """Evaluate the comparator switching function g(x, tau) = R_i*i_L + V_ramp(tau) - v_c(x)."""
        return float(self.R_i * x[0] + self.v_ramp(tau) - (self.c1 * x[2] + self.c2 * x[3]))

    def step_cycle_exact(
        self, x0: np.ndarray, force_mode: tuple[str, str] | None = None, n_scan: int = 128
    ) -> dict[str, Any]:
        """Propagate one clock period [0, T] from x0 with earliest-crossing comparator detection."""
        x_tb, _ = self._fast_flow(self._prep_on, x0, self.t_b, need_phi=False)
        g_tb = self.g_comp(x_tb, self.t_b)
        t_c_limit = self.t_max - self.t_d
        x_lim, _ = self._fast_flow(self._prep_on, x0, t_c_limit, need_phi=False)
        g_tmax = float(self.g_comp(x_lim, t_c_limit))

        forced_term = force_mode[1] if force_mode is not None else None

        if forced_term == "min_on" or (forced_term is None and g_tb >= 0.0):
            termination = "min_on"
            t_c = self.t_b
            t_s = min(self.t_b + self.t_d, self.t_max)
            x_ts, Phi_on = self._fast_flow(self._prep_on, x0, t_s, need_phi=True)
            dts_dx0 = np.zeros(4, dtype=float)
            comp_slope = float(self.c_g @ (self.A_on @ x_tb + self.b_on) + self.dv_ramp(self.t_b))
        elif forced_term == "max_duty":
            termination = "max_duty"
            t_c = None
            t_s = self.t_max
            x_ts, Phi_on = self._fast_flow(self._prep_on, x0, t_s, need_phi=True)
            dts_dx0 = np.zeros(4, dtype=float)
            comp_slope = np.nan
        else:
            upper_tau = (self.T - self.t_d) if forced_term == "comparator" else t_c_limit
            lo_tau = 0.0 if (forced_term == "comparator" and g_tb > 0.0) else self.t_b
            taus = np.linspace(lo_tau, upper_tau, n_scan)
            prep = self._prep_on
            dx0 = prep["V_inv"] @ (x0 - prep["x_eq"])
            ew = np.exp(np.outer(taus, prep["w"]))
            X_taus = prep["x_eq"][None, :] + ((ew * dx0[None, :]) @ prep["V"].T).real
            if self.shape == "exponential":
                v_ramps = self.V_rpk * (1.0 - np.exp(-taus / self.tau_r)) / self._exp_denom
            else:
                v_ramps = self.V_rpk * (taus / self.T)
            g_grid = X_taus @ self.c_g + v_ramps

            pos_indices = np.where(g_grid >= 0.0)[0]
            if len(pos_indices) == 0:
                termination = "max_duty"
                t_c = None
                t_s = self.t_max
                x_ts, Phi_on = self._fast_flow(self._prep_on, x0, t_s, need_phi=True)
                dts_dx0 = np.zeros(4, dtype=float)
                comp_slope = np.nan
            else:
                idx_first = int(pos_indices[0])
                if idx_first == 0:
                    t_c = float(lo_tau)
                else:
                    a_tau = float(taus[idx_first - 1])
                    b_tau = float(taus[idx_first])

                    def _g_tau(tau: float) -> float:
                        """Evaluate comparator function along the ON trajectory at time tau."""
                        xt, _ = self._fast_flow(self._prep_on, x0, tau, need_phi=False)
                        return self.g_comp(xt, tau)

                    t_c = float(brentq(_g_tau, a_tau, b_tau, xtol=1e-15, rtol=1e-15))
                termination = "comparator"
                t_s = t_c + self.t_d
                x_tc, Phi_tc = self._fast_flow(self._prep_on, x0, t_c, need_phi=True)
                f_on_tc = self.A_on @ x_tc + self.b_on
                comp_slope = float(self.c_g @ f_on_tc + self.dv_ramp(t_c))
                dts_dx0 = -(self.c_g @ Phi_tc) / comp_slope
                x_ts, Phi_on = self._fast_flow(self._prep_on, x0, t_s, need_phi=True)

        f_on_ts = self.A_on @ x_ts + self.b_on
        f_off_ts = self.A_off @ x_ts + self.b_off
        J_ts_plus = Phi_on + np.outer(f_on_ts - f_off_ts, dts_dx0)

        dt_rem = self.T - t_s
        x_T_ccm, Phi_off = self._fast_flow(self._prep_off, x_ts, dt_rem, need_phi=True)

        if (force_mode is not None and force_mode[0] == "CCM") or (
            (force_mode is None or force_mode[0] != "DCM") and x_T_ccm[0] > 0.0
        ):
            J_T = Phi_off @ J_ts_plus
            return {
                "x_next": x_T_ccm,
                "J": J_T,
                "pattern": "CCM",
                "termination": termination,
                "on_time_fraction": t_s / self.T,
                "t_c": t_c,
                "t_s": t_s,
                "t_z": None,
                "min_i_L": float(x_T_ccm[0]),
                "g_tb": float(g_tb),
                "g_tmax": float(g_tmax),
                "comp_slope": comp_slope,
            }

        def _i_off(s: float) -> float:
            """Return inductor current at elapsed OFF time s."""
            xs, _ = self._fast_flow(self._prep_off, x_ts, s, need_phi=False)
            return float(xs[0])

        hi_s = dt_rem if x_T_ccm[0] <= 0.0 else dt_rem * 1.05
        s_z = float(brentq(_i_off, 0.0, hi_s, xtol=1e-15, rtol=1e-15))
        s_z = min(s_z, dt_rem)
        t_z = t_s + s_z
        x_tz, Phi_off_sz = self._fast_flow(self._prep_off, x_ts, s_z, need_phi=True)
        x_tz[0] = 0.0
        J_tz_minus = Phi_off_sz @ J_ts_plus
        f_off_tz = self.A_off @ x_tz + self.b_off
        f_idle_tz = self.A_idle @ x_tz + self.b_idle
        dtz_dx0 = -J_tz_minus[0, :] / f_off_tz[0]
        J_tz_plus = J_tz_minus + np.outer(f_off_tz - f_idle_tz, dtz_dx0)
        dt_idle = self.T - t_z
        x_T, Phi_idle = self._fast_flow_idle(self._prep_idle, x_tz, dt_idle)
        J_T = Phi_idle @ J_tz_plus
        J_T[0, :] = 0.0
        return {
            "x_next": x_T,
            "J": J_T,
            "pattern": "DCM",
            "termination": termination,
            "on_time_fraction": t_s / self.T,
            "t_c": t_c,
            "t_s": t_s,
            "t_z": t_z,
            "min_i_L": 0.0,
            "g_tb": float(g_tb),
            "g_tmax": float(g_tmax),
            "comp_slope": comp_slope,
        }

    def initial_guess(self, pattern: str = "CCM") -> np.ndarray:
        """Construct an analytical power-balance initial guess for the T-periodic clock state."""
        v_out_nom = self.V_ref / self.beta
        i_out = v_out_nom / self.R
        if pattern == "DCM":
            d_est = math.sqrt(
                2.0 * self.L * self.f_s * i_out * max(v_out_nom - self.V_in, 1.0) / (self.V_in ** 2)
            )
            d_est = min(max(d_est, self.t_b / self.T + 0.02), self.D_max - 0.02)
            i_valley = 0.0
            i_peak = (self.V_in / self.L) * d_est * self.T
        else:
            d_est = 1.0 - (self.V_in - self.V_D) / v_out_nom
            d_est = min(max(d_est, self.t_b / self.T + 0.02), self.D_max - 0.02)
            i_avg = i_out / max(1.0 - d_est, 0.05)
            di = (self.V_in - i_avg * (self.r_L + self.r_ds)) * d_est * self.T / self.L
            i_valley = max(0.05, i_avg - 0.5 * di)
            i_peak = i_valley + di
        t_c_est = max(self.t_b, d_est * self.T - self.t_d)
        vc_est = self.R_i * i_peak + self.v_ramp(t_c_est)
        e_est = vc_est * (self.omega_l / self.omega_i)
        v_out_est = (self.V_ref - e_est) / self.beta
        if pattern != "DCM":
            i_avg_0 = (v_out_est / self.R) / max(self.V_in / v_out_est, 0.08)
            v_eff_in = max(1.0, self.V_in - i_avg_0 * (self.r_L + self.r_ds))
            v_eff_out = v_out_est + self.V_D + i_avg_0 * (self.r_D - self.r_ds)
            d_est = min(max(1.0 - v_eff_in / v_eff_out, self.t_b / self.T + 0.01), self.D_max - 0.01)
            i_avg = (v_out_est / self.R) / max(1.0 - d_est, 0.05)
            di = max(0.0, (self.V_in - i_avg * (self.r_L + self.r_ds)) * d_est * self.T / self.L)
            i_valley = max(0.02, i_avg - 0.5 * di)
            i_peak = i_valley + di
            t_c_est = max(self.t_b, d_est * self.T - self.t_d)
            vc_est = self.R_i * i_peak + self.v_ramp(t_c_est)
            e_est = vc_est * (self.omega_l / self.omega_i)
            v_out_est = (self.V_ref - e_est) / self.beta
        x2_est = e_est
        x1_est = (vc_est - self.c2 * x2_est) / self.c1
        return np.array([i_valley, v_out_est, x1_est, x2_est], dtype=float)

    def find_periodic_orbit(
        self,
        x_guess: np.ndarray | None = None,
        pattern_hint: str | None = None,
        force_mode: tuple[str, str] | None = None,
        tol: float = 1e-13,
        max_iter: int = 40,
    ) -> dict[str, Any]:
        """Solve P(x) - x = 0 via damped Newton-Raphson with exact analytical Jacobian."""
        if x_guess is None:
            x = self.initial_guess(pattern_hint or ("DCM" if self.R > 160.0 else "CCM"))
        else:
            x = np.array(x_guess, dtype=float).copy()

        for it in range(max_iter):
            cur_mode = (
                ("CCM", "comparator")
                if (
                    force_mode is None
                    and x_guess is None
                    and it < 4
                    and (pattern_hint or "CCM") == "CCM"
                    and self.R < 100.0
                )
                else force_mode
            )
            res = self.step_cycle_exact(x, force_mode=cur_mode)
            F = res["x_next"] - x
            norm_F = float(np.linalg.norm(F))
            if cur_mode == force_mode and norm_F <= tol * max(1.0, float(np.linalg.norm(x))):
                return self._package_orbit(x, res)
            M = res["J"] - np.eye(4, dtype=float)
            try:
                dx = np.linalg.solve(M, -F)
            except np.linalg.LinAlgError:
                dx = np.linalg.lstsq(M, -F, rcond=None)[0]

            alpha = 1.0
            best_x = x
            best_norm = norm_F
            accepted = False
            for _ in range(8):
                x_try = x + alpha * dx
                if force_mode is None and x_try[0] < 0.0:
                    x_try[0] = 0.0
                res_try = self.step_cycle_exact(x_try, force_mode=force_mode)
                norm_try = float(np.linalg.norm(res_try["x_next"] - x_try))
                if norm_try < best_norm:
                    best_x = x_try
                    best_norm = norm_try
                    accepted = True
                    break
                alpha *= 0.5
            x = best_x if accepted else (x + 0.5 * dx)
            if force_mode is None and x[0] < 0.0:
                x[0] = 0.0

        res = self.step_cycle_exact(x, force_mode=force_mode)
        norm_F = float(np.linalg.norm(res["x_next"] - x))
        if norm_F > 1e-9 * max(1.0, float(np.linalg.norm(x))):
            raise RuntimeError(f"Periodic orbit solver did not converge: residual={norm_F:.3e}")
        return self._package_orbit(x, res)

    def _package_orbit(self, x: np.ndarray, res: dict[str, Any]) -> dict[str, Any]:
        """Compute eigenvalues and package periodic orbit dictionary."""
        eigvals = np.linalg.eigvals(res["J"])
        multipliers = sort_multipliers(eigvals)
        sorted_eigs = np.array([complex(r, im) for r, im in multipliers], dtype=complex)
        rho = float(max(abs(z) for z in sorted_eigs))
        return {
            "x": x.copy(),
            "J": res["J"].copy(),
            "pattern": res["pattern"],
            "termination": res["termination"],
            "on_time_fraction": float(res["on_time_fraction"]),
            "i_L_at_clock": float(x[0]),
            "v_C_at_clock": float(x[1]),
            "v_c_at_clock": float(self.v_c(x)),
            "multipliers": multipliers,
            "eigvals": sorted_eigs,
            "spectral_radius": rho,
            "t_c": res["t_c"],
            "t_s": res["t_s"],
            "t_z": res["t_z"],
            "min_i_L": res["min_i_L"],
            "g_tb": res["g_tb"],
            "g_tmax": res["g_tmax"],
            "comp_slope": res["comp_slope"],
        }


def solve_sweep_fast(cfg: dict[str, Any], n_grid: int = 240, include_diagnostics: bool = False) -> dict[str, Any]:
    """Continue the T-periodic orbit from start to end and locate the first stability change."""
    p_start = float(cfg["sweep"]["start"])
    p_end = float(cfg["sweep"]["end"])
    start_pat = str(cfg["start_pattern"])

    m0 = FastPCMModel(cfg, p_start)
    orb0 = m0.find_periodic_orbit(pattern_hint=start_pat)
    if orb0["pattern"] != start_pat:
        raise RuntimeError(f"Start orbit pattern {orb0['pattern']} != expected {start_pat}")

    start_orbit_out = {
        "pattern": orb0["pattern"],
        "on_time_fraction": orb0["on_time_fraction"],
        "i_L_at_clock": orb0["i_L_at_clock"],
        "v_C_at_clock": orb0["v_C_at_clock"],
        "v_c_at_clock": orb0["v_c_at_clock"],
        "multipliers": orb0["multipliers"],
    }

    p_grid = np.linspace(p_start, p_end, n_grid)
    orbits: list[dict[str, Any]] = [orb0]
    x_prev = orb0["x"].copy()

    for k in range(1, n_grid):
        mk = FastPCMModel(cfg, float(p_grid[k]))
        orb_k = mk.find_periodic_orbit(x_guess=x_prev)
        orbits.append(orb_k)
        x_prev = orb_k["x"].copy()

    def eval_at(
        p_val: float, x_hint: np.ndarray, force_mode: tuple[str, str] | None = None
    ) -> tuple[FastPCMModel, dict[str, Any]]:
        """Evaluate model and periodic orbit at parameter value p_val."""
        m = FastPCMModel(cfg, p_val)
        orb = m.find_periodic_orbit(x_guess=x_hint, force_mode=force_mode)
        return m, orb

    def classify_smooth(p_crit: float, orb_before: dict[str, Any], orb_crit: dict[str, Any]) -> dict[str, Any]:
        """Classify a smooth unit-circle crossing into period_doubling, neimark_sacker, or fold."""
        direction = "loss" if orb_before["spectral_radius"] < 1.0 else "gain"
        eigs = orb_crit["eigvals"]
        dists = np.abs(np.abs(eigs) - 1.0)
        min_dist = float(np.min(dists))
        crit_eigs = [z for z in eigs if abs(abs(z) - 1.0) <= max(1e-4, 10.0 * min_dist)]
        T = 1.0 / float(cfg["f_s"])
        if len(crit_eigs) >= 2 and abs(crit_eigs[0].imag) > 1e-4:
            mechanism = "neimark_sacker"
            c_mults = sort_multipliers(np.array(crit_eigs[:2], dtype=complex))
            arg_lam = abs(math.atan2(crit_eigs[0].imag, crit_eigs[0].real))
            osc_freq = float(arg_lam / (2.0 * math.pi * T))
        else:
            z0 = crit_eigs[0]
            if z0.real < 0.0:
                mechanism = "period_doubling"
                c_mults = [[float(z0.real), 0.0]]
                osc_freq = None
            else:
                mechanism = "fold"
                c_mults = [[float(z0.real), 0.0]]
                osc_freq = None
        return {
            "parameter_value": float(p_crit),
            "direction": direction,
            "mechanism": mechanism,
            "border": None,
            "critical_multipliers": c_mults,
            "oscillation_frequency_hz": osc_freq,
            "spectral_radius_before": None,
            "spectral_radius_after": None,
        }

    def find_dcm_border(
        p_lo: float, orb_lo: dict[str, Any], p_hi: float, orb_hi: dict[str, Any]
    ) -> tuple[str, float, dict[str, Any], dict[str, Any]]:
        """Locate a CCM <-> DCM border on [p_lo, p_hi] where termination is constant."""
        term = orb_lo["termination"]
        ccm_sig = ("CCM", term)
        x_ccm_hint = orb_lo["x"] if orb_lo["pattern"] == "CCM" else orb_hi["x"]
        p_border = float(
            brentq(
                lambda pv: eval_at(pv, x_ccm_hint, force_mode=ccm_sig)[1]["min_i_L"],
                p_lo,
                p_hi,
                xtol=1e-13,
                rtol=1e-13,
            )
        )
        sig_lo = (orb_lo["pattern"], term)
        sig_hi = (orb_hi["pattern"], term)
        _, orb_before = eval_at(p_border, orb_lo["x"], force_mode=sig_lo)
        _, orb_after = eval_at(p_border, orb_before["x"], force_mode=sig_hi)
        return ("dcm", p_border, orb_before, orb_after)

    def resolve_interval_borders(
        p_a: float, orb_a: dict[str, Any], p_b: float, orb_b: dict[str, Any]
    ) -> list[tuple[str, float, dict[str, Any], dict[str, Any]]]:
        """Resolve all conduction and termination borders inside [p_a, p_b] in sweep order."""
        if orb_a["termination"] == orb_b["termination"]:
            if orb_a["pattern"] != orb_b["pattern"]:
                return [find_dcm_border(p_a, orb_a, p_b, orb_b)]
            return []

        lo, hi = p_a, p_b
        orb_lo, orb_hi = orb_a, orb_b
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            _, orb_m = eval_at(mid, orb_lo["x"])
            if orb_m["termination"] == orb_a["termination"]:
                lo, orb_lo = mid, orb_m
            else:
                hi, orb_hi = mid, orb_m

        pat_at_term = orb_lo["pattern"] if orb_a["termination"] != "comparator" else orb_hi["pattern"]
        comp_sig = (pat_at_term, "comparator")
        x_comp_hint = orb_lo["x"] if orb_lo["termination"] == "comparator" else orb_hi["x"]
        if "max_duty" in (orb_a["termination"], orb_b["termination"]):
            b_type = "max_duty"
            g_key = "g_tmax"
        else:
            b_type = "min_on"
            g_key = "g_tb"

        try:
            p_term = float(
                brentq(
                    lambda pv: eval_at(pv, x_comp_hint, force_mode=comp_sig)[1][g_key],
                    lo,
                    hi,
                    xtol=1e-13,
                    rtol=1e-13,
                )
            )
        except ValueError:
            p_term = 0.5 * (lo + hi)

        sig_term_pre = (pat_at_term, orb_a["termination"])
        sig_term_post = (pat_at_term, orb_b["termination"])
        _, orb_term_pre = eval_at(p_term, orb_lo["x"], force_mode=sig_term_pre)
        _, orb_term_post = eval_at(p_term, orb_term_pre["x"], force_mode=sig_term_post)

        events: list[tuple[str, float, dict[str, Any], dict[str, Any]]] = []
        if orb_a["pattern"] != orb_term_pre["pattern"]:
            events.append(find_dcm_border(p_a, orb_a, lo, orb_lo))
        events.append((b_type, p_term, orb_term_pre, orb_term_post))
        if orb_term_post["pattern"] != orb_b["pattern"] and abs(p_b - hi) > 1e-9 * abs(p_b):
            try:
                events.append(find_dcm_border(hi, orb_hi, p_b, orb_b))
            except Exception:
                pass
        return events

    first_change = None
    borders_found = []

    for k in range(1, n_grid):
        p_a, p_b = float(p_grid[k - 1]), float(p_grid[k])
        orb_a, orb_b = orbits[k - 1], orbits[k]
        sig_a = (orb_a["pattern"], orb_a["termination"])
        sig_b = (orb_b["pattern"], orb_b["termination"])
        x_a = orb_a["x"]

        if sig_a == sig_b:
            rho_a, rho_b = orb_a["spectral_radius"], orb_b["spectral_radius"]
            if first_change is None and (rho_a - 1.0) * (rho_b - 1.0) <= 0.0 and abs(rho_a - rho_b) > 1e-12:
                p_crit = float(
                    brentq(
                        lambda pv: eval_at(pv, x_a, force_mode=sig_a)[1]["spectral_radius"] - 1.0,
                        p_a,
                        p_b,
                        xtol=1e-13,
                        rtol=1e-13,
                    )
                )
                _, orb_crit = eval_at(p_crit, x_a, force_mode=sig_a)
                first_change = classify_smooth(p_crit, orb_a, orb_crit)
            elif first_change is None and max(rho_a, rho_b) > 0.985:
                dp_fd = 1e-3 * (p_b - p_a)
                _, orb_ap = eval_at(p_a + dp_fd, x_a, force_mode=sig_a)
                _, orb_bm = eval_at(p_b - dp_fd, orb_b["x"], force_mode=sig_a)
                s_a = (orb_ap["spectral_radius"] - rho_a) / dp_fd
                s_b = (rho_b - orb_bm["spectral_radius"]) / dp_fd
                step_dir = 1.0 if p_b > p_a else -1.0
                if (rho_a < 1.0 and s_a * step_dir > 0.0 and s_b * step_dir < 0.0) or (
                    rho_a > 1.0 and s_a * step_dir < 0.0 and s_b * step_dir > 0.0
                ):
                    p_ext = p_a + (s_a / (s_a - s_b)) * (p_b - p_a)
                    _, orb_ext = eval_at(p_ext, x_a, force_mode=sig_a)
                    if (rho_a - 1.0) * (orb_ext["spectral_radius"] - 1.0) <= 0.0:
                        p_crit = float(
                            brentq(
                                lambda pv: eval_at(pv, x_a, force_mode=sig_a)[1]["spectral_radius"] - 1.0,
                                p_a,
                                p_ext,
                                xtol=1e-13,
                                rtol=1e-13,
                            )
                        )
                        _, orb_crit = eval_at(p_crit, x_a, force_mode=sig_a)
                        first_change = classify_smooth(p_crit, orb_a, orb_crit)
        else:
            interval_events = resolve_interval_borders(p_a, orb_a, p_b, orb_b)
            prev_p = p_a
            prev_orb = orb_a
            for b_type, p_border, orb_before, orb_after in interval_events:
                rho_before = orb_before["spectral_radius"]
                rho_after = orb_after["spectral_radius"]
                borders_found.append((b_type, float(p_border), float(rho_before), float(rho_after)))

                rho_prev = prev_orb["spectral_radius"]
                sig_prev = (prev_orb["pattern"], prev_orb["termination"])
                if (
                    first_change is None
                    and (rho_prev - 1.0) * (rho_before - 1.0) < 0.0
                    and abs(rho_prev - 1.0) > 1e-9
                    and abs(rho_before - 1.0) > 1e-6
                ):
                    p_crit = float(
                        brentq(
                            lambda pv: eval_at(pv, prev_orb["x"], force_mode=sig_prev)[1]["spectral_radius"] - 1.0,
                            prev_p,
                            p_border,
                            xtol=1e-13,
                            rtol=1e-13,
                        )
                    )
                    _, orb_crit = eval_at(p_crit, prev_orb["x"], force_mode=sig_prev)
                    first_change = classify_smooth(p_crit, prev_orb, orb_crit)

                if first_change is None and (rho_before - 1.0) * (rho_after - 1.0) < 0.0:
                    direction = "loss" if rho_before < 1.0 else "gain"
                    first_change = {
                        "parameter_value": float(p_border),
                        "direction": direction,
                        "mechanism": "border_collision",
                        "border": b_type,
                        "critical_multipliers": None,
                        "oscillation_frequency_hz": None,
                        "spectral_radius_before": float(rho_before),
                        "spectral_radius_after": float(rho_after),
                    }
                prev_p = p_border
                prev_orb = orb_after

            rho_prev = prev_orb["spectral_radius"]
            rho_b = orb_b["spectral_radius"]
            if (
                first_change is None
                and (rho_prev - 1.0) * (rho_b - 1.0) < 0.0
                and abs(rho_prev - 1.0) > 1e-6
                and abs(rho_b - 1.0) > 1e-9
            ):
                p_crit = float(
                    brentq(
                        lambda pv: eval_at(pv, prev_orb["x"], force_mode=sig_b)[1]["spectral_radius"] - 1.0,
                        prev_p,
                        p_b,
                        xtol=1e-13,
                        rtol=1e-13,
                    )
                )
                _, orb_crit = eval_at(p_crit, prev_orb["x"], force_mode=sig_b)
                first_change = classify_smooth(p_crit, prev_orb, orb_crit)

    out = {
        "case_id": cfg["case_id"],
        "start_orbit": start_orbit_out,
        "first_stability_change": first_change,
    }
    if include_diagnostics:
        out["borders"] = borders_found
        out["_trace"] = {
            "p": [float(p) for p in p_grid],
            "rho": [float(o["spectral_radius"]) for o in orbits],
            "pattern": [str(o["pattern"]) for o in orbits],
            "termination": [str(o["termination"]) for o in orbits],
            "v_c": [float(o["v_c_at_clock"]) for o in orbits],
            "i_L": [float(o["i_L_at_clock"]) for o in orbits],
            "v_C": [float(o["v_C_at_clock"]) for o in orbits],
            "comp_slope": [float(o["comp_slope"]) for o in orbits],
        }
    return out


def main() -> None:
    """Command-line entry point: read config.json, solve sweep, and write output.json."""
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: python3 pcm.py <config.json> <output.json>\n")
        sys.exit(2)
    in_path, out_path = sys.argv[1], sys.argv[2]
    with open(in_path, "r", encoding="utf-8") as fh:
        cfg = json.load(fh)
    result = solve_sweep_fast(cfg, n_grid=240, include_diagnostics=False)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)


if __name__ == "__main__":
    main()
