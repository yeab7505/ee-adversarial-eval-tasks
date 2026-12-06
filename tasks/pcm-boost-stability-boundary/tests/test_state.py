"""Verifier for pcm-boost-stability-boundary.

The submitted program /root/solver/pcm.py is executed once per hidden case (h01..h12) in a
fresh temporary working directory as an unprivileged user (`runner`), with a 180-second
wall-time limit, one BLAS thread, and a read-only input configuration file. Its JSON output
is verified against the output contract, an independent one-period physics simulation check,
and reference solutions computed by two independent methods (exact piecewise-affine saltation
flows and event-driven DOP853 integration).
"""

from __future__ import annotations

import json
import math
import os
import pwd
import shutil
import signal
import stat
import subprocess
import tempfile
import time
from typing import Any

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.optimize import brentq, linear_sum_assignment

SUBMISSION = os.environ.get("PCM_SUBMISSION_PATH", "/root/solver/pcm.py")
CASES_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases.json")

# Wall-time limit per case (seconds): 180 s is > 90x the reference oracle runtime (~0.85 s/case)
# and allows generous headroom for adaptive event-driven ODE shooting implementations.
TIME_LIMIT_S = 180

# Maximum allowed byte size for submitted script and output JSON (16 MiB) to prevent memory exhaustion.
MAX_FILE_BYTES = 16 * 1024 * 1024

# Number of hidden evaluation cases in cases.json.
EXPECTED_CASES = 12

# Relative tolerance for start_orbit scalar clock observables (on_time_fraction, i_L_at_clock,
# v_C_at_clock, v_c_at_clock). Rationale: converged exact or event-driven ODE solvers agree to
# <= 1.24e-10 relative, whereas omitting capacitor ESR, conduction losses, propagation delay, or
# exponential ramp curvature shifts these quantities by >= 1e-3 to 5e-2 relative. 1e-4 corresponds
# to ~0.4 mA on 4 A and ~3.6 mV on 36 V.
REL_TOL_ORBIT = 1e-4

# Absolute complex-plane tolerance |lambda_hat - lambda_ref| for start_orbit Floquet multipliers
# matched via the Hungarian algorithm. Rationale: Oracle and DOP853 finite-difference Jacobians
# agree to <= 1.72e-6 across all cases (< 1/100 of 2e-4), while omitting the ESR jump or ramp
# curvature shifts multipliers by >= 1e-2.
ABS_TOL_MULT = 2e-4

# Relative periodicity residual tolerance ||P(x0) - x0|| / ||x0|| for the independent one-period
# physics verification check from the reported start_orbit state. Rationale: verifies that the
# reported state is a genuine T-periodic fixed point of the converter dynamics (true fixed points
# reconstructed from 1e-4-accurate clock observables achieve < 1e-5 residual).
REL_TOL_PHYSICS = 1e-5

# Relative tolerance for first_stability_change.parameter_value. Rationale: Oracle and DOP853
# cross-check agree to <= 1.25e-5 relative (< 1/160 of 2e-3), every smooth bifurcation is >= 18.95x this
# tolerance from any regime border, and the narrowest graded instability window (h11) is 19x this tolerance wide.
REL_TOL_PARAM = 2e-3

# Absolute complex-plane tolerance for first_stability_change.critical_multipliers at smooth
# bifurcations. Rationale: locating p* within 2e-3 relative moves the unit-circle multiplier by
# at most |d(lambda)/dp| * Delta_p <= 2e-3, well within 5e-3.
ABS_TOL_CRIT_MULT = 5e-3

# Relative tolerance for first_stability_change.oscillation_frequency_hz at Neimark-Sacker
# bifurcations. Rationale: locating p* within 2e-3 relative shifts arg(lambda)/(2*pi*T) by
# <= 1.5e-3 relative (< 1/6 of 1e-2), whereas averaged models miss the frequency by > 15%.
REL_TOL_FREQ = 1e-2

# Absolute tolerance for spectral_radius_before and spectral_radius_after at border collisions.
# Rationale: Oracle and DOP853 cross-check agree to <= 6.46e-5 (< 1/75 of 5e-3), and every border
# collision in the suite has |rho_before - 1| >= 0.011 and |rho_after - 1| >= 0.011 (> 2x 5e-3).
ABS_TOL_RHO = 5e-3

with open(CASES_FILE, "r", encoding="utf-8") as _fh:
    CASES = json.load(_fh)["cases"]

_RUNS: dict[str, dict[str, Any]] = {}


def _runner_ids() -> tuple[int, int] | None:
    """Return (uid, gid) of the unprivileged `runner` user (or `nobody` fallback) when running as root."""
    if os.geteuid() != 0:
        return None
    for username in ("runner", "nobody"):
        try:
            pw = pwd.getpwnam(username)
            return pw.pw_uid, pw.pw_gid
        except KeyError:
            continue
    return 65534, 65534


def _kill_runner_processes() -> None:
    """Terminate any lingering processes owned by the unprivileged runner UID after a case finishes."""
    ids = _runner_ids()
    if ids is not None:
        subprocess.run(
            ["pkill", "-KILL", "-u", str(ids[0])],
            check=False,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )


def _read_regular_bytes(path: str, max_bytes: int = MAX_FILE_BYTES) -> bytes:
    """Read a regular non-symlink file using O_NONBLOCK | O_NOFOLLOW and verify stat.S_ISREG."""
    flags = os.O_RDONLY | os.O_NONBLOCK | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(path, flags)
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise OSError(f"{path} is not a regular file")
        if info.st_size > max_bytes:
            raise OSError(f"{path} exceeds {max_bytes} bytes")
        chunks: list[bytes] = []
        rem = max_bytes + 1
        while rem > 0:
            chunk = os.read(fd, min(65536, rem))
            if not chunk:
                break
            chunks.append(chunk)
            rem -= len(chunk)
        data = b"".join(chunks)
        if len(data) > max_bytes:
            raise OSError(f"{path} exceeds {max_bytes} bytes")
        return data
    finally:
        os.close(fd)


def _run_case(case: dict[str, Any]) -> dict[str, Any]:
    """Execute /root/solver/pcm.py on one case in an isolated temporary directory and cache result."""
    name = case["name"]
    if name in _RUNS:
        return _RUNS[name]

    ids = _runner_ids()
    work = tempfile.mkdtemp(prefix=f"case_{name}_", dir="/tmp")
    try:
        os.chmod(work, 0o755)
        sub_dir = os.path.join(work, "solver")
        in_dir = os.path.join(work, "input")
        out_dir = os.path.join(work, "output")
        run_dir = os.path.join(work, "cwd")
        tmp_dir = os.path.join(work, "tmp")
        for d in (sub_dir, in_dir, out_dir, run_dir, tmp_dir):
            os.makedirs(d)

        prog = os.path.join(sub_dir, "pcm.py")
        raw_sub = _read_regular_bytes(SUBMISSION)
        with open(prog, "wb") as fh:
            fh.write(raw_sub)
        in_path = os.path.join(in_dir, "config.json")
        with open(in_path, "w", encoding="utf-8") as fh:
            json.dump(case["input"], fh)

        for p in (prog, in_path):
            os.chmod(p, 0o444)
        for d in (sub_dir, in_dir, run_dir):
            os.chmod(d, 0o555)

        if ids is not None:
            uid, gid = ids
            os.chown(out_dir, uid, gid)
            os.chown(tmp_dir, uid, gid)
        os.chmod(out_dir, 0o700)
        os.chmod(tmp_dir, 0o700)

        out_path = os.path.join(out_dir, "output.json")
        env = {
            "PATH": "/usr/local/bin:/usr/bin:/bin",
            "HOME": tmp_dir,
            "TMPDIR": tmp_dir,
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
        }

        popen_kwargs: dict[str, Any] = {}
        if ids is not None:
            popen_kwargs["user"] = ids[0]
            popen_kwargs["group"] = ids[1]
            popen_kwargs["extra_groups"] = []

        t0 = time.monotonic()
        timed_out = False
        with tempfile.TemporaryFile() as err_file:
            proc = subprocess.Popen(
                ["python3", prog, in_path, out_path],
                cwd=run_dir,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=err_file,
                start_new_session=True,
                **popen_kwargs,
            )
            try:
                proc.wait(timeout=TIME_LIMIT_S)
            except subprocess.TimeoutExpired:
                timed_out = True
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait()
            elapsed = time.monotonic() - t0
            _kill_runner_processes()
            err_file.seek(0, os.SEEK_END)
            sz = err_file.tell()
            err_file.seek(max(0, sz - 2000))
            stderr_tail = err_file.read().decode("utf-8", errors="replace")

        is_symlink = os.path.islink(out_path)
        real_out = os.path.realpath(out_path)
        real_out_dir = os.path.realpath(out_dir)
        inside_out_dir = os.path.commonpath([real_out_dir, real_out]) == real_out_dir
        is_regular = False
        data = None
        parse_err = None
        if os.path.lexists(out_path) and (not is_symlink) and inside_out_dir:
            try:
                raw_bytes = _read_regular_bytes(out_path)
                is_regular = True
                data = json.loads(raw_bytes.decode("utf-8"))
            except Exception as exc:  # noqa: BLE001
                parse_err = str(exc)

        res = {
            "returncode": proc.returncode,
            "timed_out": timed_out,
            "elapsed": elapsed,
            "stderr": stderr_tail,
            "exists": os.path.lexists(out_path),
            "is_symlink": is_symlink,
            "inside_out_dir": inside_out_dir,
            "is_regular": is_regular,
            "data": data,
            "parse_err": parse_err,
        }
        print(f"[{name}] rc={proc.returncode} timed_out={timed_out} elapsed={elapsed:.2f}s")
        _RUNS[name] = res
        return res
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _is_finite_number(val: Any) -> bool:
    """Return True if val is an int or float (not bool) and is finite."""
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def _validate_and_get_data(case: dict[str, Any], res: dict[str, Any]) -> dict[str, Any]:
    """Validate execution, anti-symlink security, and JSON schema for a case run."""
    name = case["name"]
    assert not res["timed_out"], f"{name}: exceeded {TIME_LIMIT_S} s wall-time limit"
    assert res["returncode"] == 0, (
        f"{name}: exited with code {res['returncode']}; stderr: {res['stderr'][-500:]}"
    )
    assert res["exists"], f"{name}: no output file written at OUTPUT_JSON path"
    assert not res["is_symlink"], f"{name}: output file must not be a symlink"
    assert res["inside_out_dir"], f"{name}: output realpath escaped expected output directory"
    assert res["is_regular"], f"{name}: output is not a regular file ({res['parse_err']})"
    assert res["parse_err"] is None and isinstance(res["data"], dict), (
        f"{name}: invalid JSON output ({res['parse_err']})"
    )

    data = res["data"]
    for key in ("start_orbit", "first_stability_change"):
        assert key in data, f"{name}: missing required top-level key {key!r}"
    assert "case_id" in data, f"{name}: missing required top-level key 'case_id'"
    expected_id = case["input"]["case_id"]
    assert data["case_id"] == expected_id, (
        f"{name}: case_id {data['case_id']!r} must be copied from config.json ({expected_id!r})"
    )

    so = data["start_orbit"]
    assert isinstance(so, dict), f"{name}: start_orbit must be a JSON object"
    for k in ("pattern", "on_time_fraction", "i_L_at_clock", "v_C_at_clock", "v_c_at_clock", "multipliers"):
        assert k in so, f"{name}: start_orbit missing key {k!r}"
    assert so["pattern"] in ("CCM", "DCM"), f"{name}: invalid start_orbit.pattern {so['pattern']!r}"
    for k in ("on_time_fraction", "i_L_at_clock", "v_C_at_clock", "v_c_at_clock"):
        assert _is_finite_number(so[k]), f"{name}: start_orbit.{k} is not a finite number"
    assert 0.0 < float(so["on_time_fraction"]) < 1.0, f"{name}: on_time_fraction out of (0, 1)"

    mults = so["multipliers"]
    assert isinstance(mults, list) and len(mults) == 4, (
        f"{name}: start_orbit.multipliers must be a list of 4 [re, im] pairs"
    )
    for idx, pair in enumerate(mults):
        assert isinstance(pair, list) and len(pair) == 2 and all(_is_finite_number(x) for x in pair), (
            f"{name}: start_orbit.multipliers[{idx}] is not a finite [re, im] pair"
        )
    mods = [math.hypot(float(p[0]), float(p[1])) for p in mults]
    for i in range(3):
        assert mods[i] + 1e-7 >= mods[i + 1], (
            f"{name}: start_orbit.multipliers not sorted by decreasing modulus at index {i}"
        )
    for i in range(3):
        re_a, im_a = float(mults[i][0]), float(mults[i][1])
        re_b, im_b = float(mults[i + 1][0]), float(mults[i + 1][1])
        scale = max(1.0, abs(re_a), abs(im_a))
        is_conj_pair = abs(im_a) > 1e-9 and abs(re_a - re_b) <= 1e-6 * scale and abs(im_a + im_b) <= 1e-6 * scale
        if is_conj_pair:
            assert im_a > 0.0, (
                f"{name}: start_orbit.multipliers conjugate pair at indices {i},{i + 1} must list +im before -im"
            )

    fsc = data["first_stability_change"]
    if fsc is not None:
        assert isinstance(fsc, dict), f"{name}: first_stability_change must be null or object"
        req_fsc = (
            "parameter_value",
            "direction",
            "mechanism",
            "border",
            "critical_multipliers",
            "oscillation_frequency_hz",
            "spectral_radius_before",
            "spectral_radius_after",
        )
        for k in req_fsc:
            assert k in fsc, f"{name}: first_stability_change missing key {k!r}"
        assert _is_finite_number(fsc["parameter_value"]), f"{name}: parameter_value not finite"
        assert fsc["direction"] in ("loss", "gain"), f"{name}: invalid direction {fsc['direction']!r}"
        assert fsc["mechanism"] in (
            "period_doubling",
            "neimark_sacker",
            "fold",
            "border_collision",
        ), f"{name}: invalid mechanism {fsc['mechanism']!r}"
        if fsc["mechanism"] == "border_collision":
            assert fsc["border"] in ("dcm", "max_duty", "min_on"), (
                f"{name}: invalid border {fsc['border']!r} for border_collision"
            )
            assert fsc["critical_multipliers"] is None, f"{name}: critical_multipliers must be null for border_collision"
            assert fsc["oscillation_frequency_hz"] is None, f"{name}: oscillation_frequency_hz must be null for border_collision"
            for rk in ("spectral_radius_before", "spectral_radius_after"):
                assert _is_finite_number(fsc[rk]), f"{name}: {rk} must be a finite number for border_collision"
        else:
            assert fsc["border"] is None, f"{name}: border must be null for smooth mechanism {fsc['mechanism']!r}"
            assert fsc["spectral_radius_before"] is None and fsc["spectral_radius_after"] is None, (
                f"{name}: spectral_radius_before/after must be null for smooth mechanism {fsc['mechanism']!r}"
            )
            cm = fsc["critical_multipliers"]
            expected_len = 2 if fsc["mechanism"] == "neimark_sacker" else 1
            assert isinstance(cm, list) and len(cm) == expected_len, (
                f"{name}: critical_multipliers must be a list of {expected_len} [re, im] pair(s)"
            )
            for idx, pair in enumerate(cm):
                assert isinstance(pair, list) and len(pair) == 2 and all(_is_finite_number(x) for x in pair), (
                    f"{name}: critical_multipliers[{idx}] is not a finite [re, im] pair"
                )
            if fsc["mechanism"] == "neimark_sacker":
                assert float(cm[0][1]) > 0.0 and float(cm[1][1]) < 0.0, (
                    f"{name}: neimark_sacker critical_multipliers must be the conjugate pair with +im first"
                )
                assert _is_finite_number(fsc["oscillation_frequency_hz"]) and float(fsc["oscillation_frequency_hz"]) > 0.0, (
                    f"{name}: oscillation_frequency_hz must be a positive finite number for neimark_sacker"
                )
            else:
                assert fsc["oscillation_frequency_hz"] is None, (
                    f"{name}: oscillation_frequency_hz must be null for {fsc['mechanism']!r}"
                )

    return data


def _simulate_one_period_verifier(cfg: dict[str, Any], p_val: float, x0: np.ndarray) -> tuple[np.ndarray, float]:
    """Independent verifier physics model: propagate one period [0, T] from x0 at parameter p_val."""
    c = dict(cfg)
    ramp = dict(c["ramp"])
    comp = dict(c["comp"])
    param = c["sweep"]["parameter"]
    if param == "V_rpk":
        ramp["V_rpk"] = float(p_val)
    else:
        c[param] = float(p_val)

    f_s = float(c["f_s"])
    T = 1.0 / f_s
    L = float(c["L"])
    r_L = float(c["r_L"])
    r_ds = float(c["r_ds"])
    V_D = float(c["V_D"])
    r_D = float(c["r_D"])
    C = float(c["C"])
    r_C = float(c["r_C"])
    R = float(c["R_load"])
    V_in = float(c["V_in"])
    R_i = float(c["R_i"])
    t_b = float(c["t_b"])
    t_d = float(c["t_d"])
    t_max = float(c["D_max"]) * T

    shape = str(ramp["shape"])
    V_rpk = float(ramp["V_rpk"])
    tau_r = float(ramp.get("tau_r", T))
    exp_den = (1.0 - math.exp(-T / tau_r)) if shape == "exponential" else 1.0

    beta = float(c["beta"])
    V_ref = float(c["V_ref"])
    omega_i = float(comp["omega_i"])
    omega_z = float(comp["omega_z"])
    omega_p = float(comp["omega_p"])
    omega_l = 0.5 * omega_z

    c1 = 1.0 - omega_l / omega_z
    c2 = omega_i / omega_z
    alpha = R / (R + r_C)
    r_par = R * r_C / (R + r_C)
    inv_RC = 1.0 / ((R + r_C) * C)

    def build_ab(mode: str) -> tuple[np.ndarray, np.ndarray]:
        """Build affine state matrices (A, b) for mode ON, OFF, or IDLE."""
        A = np.zeros((4, 4), dtype=float)
        b = np.zeros(4, dtype=float)
        if mode == "ON":
            A[0, 0] = -(r_L + r_ds) / L
            b[0] = V_in / L
            A[1, 1] = -inv_RC
            dv_di, dv_dv = 0.0, alpha
        elif mode == "OFF":
            A[0, 0] = -(r_L + r_D + r_par) / L
            A[0, 1] = -alpha / L
            b[0] = (V_in - V_D) / L
            A[1, 0] = alpha / C
            A[1, 1] = -inv_RC
            dv_di, dv_dv = r_par, alpha
        else:
            A[1, 1] = -inv_RC
            dv_di, dv_dv = 0.0, alpha
        A[2, 2] = -omega_l
        A[2, 3] = omega_i
        A[3, 0] = -omega_p * beta * dv_di
        A[3, 1] = -omega_p * beta * dv_dv
        A[3, 3] = -omega_p
        b[3] = omega_p * V_ref
        return A, b

    A_on, b_on = build_ab("ON")
    A_off, b_off = build_ab("OFF")
    A_idle, b_idle = build_ab("IDLE")

    def flow(A: np.ndarray, b: np.ndarray, x_in: np.ndarray, dt: float) -> np.ndarray:
        """Exact affine matrix-exponential state propagation over interval dt."""
        if dt <= 0.0:
            return x_in.copy()
        M = np.zeros((5, 5), dtype=float)
        M[:4, :4] = A * dt
        M[:4, 4] = b * dt
        E = expm(M)
        z = np.append(x_in, 1.0)
        return (E @ z)[:4]

    def g_val(tau: float) -> float:
        """Evaluate comparator trip function at elapsed time tau during ON mode."""
        xt = flow(A_on, b_on, x0, tau)
        vr = (
            V_rpk * (1.0 - math.exp(-tau / tau_r)) / exp_den
            if shape == "exponential"
            else V_rpk * (tau / T)
        )
        return float(R_i * xt[0] + vr - (c1 * xt[2] + c2 * xt[3]))

    t_c_lim = t_max - t_d
    if g_val(t_b) >= 0.0:
        t_s = min(t_b + t_d, t_max)
    else:
        taus = np.linspace(t_b, t_c_lim, 128)
        g_grid = [g_val(float(t)) for t in taus]
        pos_idx = [idx for idx, gv in enumerate(g_grid) if gv >= 0.0]
        if not pos_idx:
            t_s = t_max
        else:
            i_first = pos_idx[0]
            t_c = float(brentq(g_val, float(taus[i_first - 1]), float(taus[i_first]), xtol=1e-14, rtol=1e-14))
            t_s = t_c + t_d

    x_ts = flow(A_on, b_on, x0, t_s)
    dt_rem = T - t_s
    x_T_ccm = flow(A_off, b_off, x_ts, dt_rem)
    if x_T_ccm[0] > 0.0:
        return x_T_ccm, t_s / T

    s_z = float(brentq(lambda s: float(flow(A_off, b_off, x_ts, s)[0]), 0.0, dt_rem, xtol=1e-14, rtol=1e-14))
    x_tz = flow(A_off, b_off, x_ts, s_z)
    x_tz[0] = 0.0
    x_T = flow(A_idle, b_idle, x_tz, dt_rem - s_z)
    x_T[0] = 0.0
    return x_T, t_s / T


def test_case_count() -> None:
    """Verify that the test suite holds all 12 hidden evaluation cases."""
    assert len(CASES) == EXPECTED_CASES, f"Expected {EXPECTED_CASES} cases, found {len(CASES)}"
    assert all(not c.get("public", False) for c in CASES), "All graded cases in cases.json must be hidden"


def test_submission_exists() -> None:
    """Verify that the submitted solver /root/solver/pcm.py exists and is a regular non-symlink file."""
    assert os.path.isfile(SUBMISSION) and not os.path.islink(SUBMISSION), (
        f"{SUBMISSION} is missing or is a symlink"
    )
    _read_regular_bytes(SUBMISSION)


@pytest.mark.parametrize("case", CASES, ids=[c["name"] for c in CASES])
def test_output_contract(case: dict[str, Any]) -> None:
    """Verify execution within 180 s, regular non-symlink output, JSON schema, case_id, and multiplier ordering."""
    if not os.path.isfile(SUBMISSION):
        pytest.fail(f"{SUBMISSION} missing")
    _validate_and_get_data(case, _run_case(case))


@pytest.mark.parametrize("case", CASES, ids=[c["name"] for c in CASES])
def test_start_orbit_and_physics(case: dict[str, Any]) -> None:
    """Verify start_orbit observables, Hungarian-matched multipliers, and independent 1T physics closure."""
    if not os.path.isfile(SUBMISSION):
        pytest.fail(f"{SUBMISSION} missing")
    name = case["name"]
    data = _validate_and_get_data(case, _run_case(case))
    so = data["start_orbit"]
    ref_so = case["reference"]["start_orbit"]

    assert so["pattern"] == ref_so["pattern"], (
        f"{name}: start_orbit.pattern={so['pattern']!r} != expected {ref_so['pattern']!r}"
    )

    for field in ("on_time_fraction", "i_L_at_clock", "v_C_at_clock", "v_c_at_clock"):
        v_hat = float(so[field])
        v_ref = float(ref_so[field])
        denom = max(abs(v_ref), 1e-12)
        if field == "i_L_at_clock" and ref_so["pattern"] == "DCM":
            assert abs(v_hat - v_ref) <= 1e-6, f"{name}: DCM i_L_at_clock={v_hat} != 0"
        else:
            rel_err = abs(v_hat - v_ref) / denom
            assert rel_err <= REL_TOL_ORBIT, (
                f"{name}: start_orbit.{field} reported {v_hat:.8g} vs ref {v_ref:.8g} "
                f"(rel_err={rel_err:.3e} > {REL_TOL_ORBIT:g})"
            )

    # Optimal matching of the 4 Floquet multipliers via the Hungarian algorithm
    hat_c = [complex(float(p[0]), float(p[1])) for p in so["multipliers"]]
    ref_c = [complex(float(p[0]), float(p[1])) for p in ref_so["multipliers"]]
    cost = np.zeros((4, 4), dtype=float)
    for i in range(4):
        for j in range(4):
            cost[i, j] = abs(hat_c[i] - ref_c[j])
    row_ind, col_ind = linear_sum_assignment(cost)
    max_mult_err = float(max(cost[i, j] for i, j in zip(row_ind, col_ind)))
    assert max_mult_err <= ABS_TOL_MULT, (
        f"{name}: start_orbit.multipliers worst matched error {max_mult_err:.3e} > {ABS_TOL_MULT:g}"
    )

    # Independent one-period physics simulation check from the reported clock state
    cfg = case["input"]
    p_start = float(cfg["sweep"]["start"])
    i_L0 = float(so["i_L_at_clock"])
    v_C0 = float(so["v_C_at_clock"])
    v_c0 = float(so["v_c_at_clock"])

    comp = cfg["comp"]
    omega_i = float(comp["omega_i"])
    omega_z = float(comp["omega_z"])
    omega_l = 0.5 * omega_z
    c1 = 1.0 - omega_l / omega_z
    c2 = omega_i / omega_z

    def x2_resid(x2_val: float) -> float:
        """Compute scalar periodicity residual x2(T) - x2(0) given x2(0) and reported (i_L0, v_C0, v_c0)."""
        x1_val = (v_c0 - c2 * x2_val) / c1
        x0_vec = np.array([i_L0, v_C0, x1_val, x2_val], dtype=float)
        xT_vec, _ = _simulate_one_period_verifier(cfg, p_start, x0_vec)
        return float(xT_vec[3] - x2_val)

    x2_sol = float(brentq(x2_resid, -0.5, 0.5, xtol=1e-12, rtol=1e-12))
    x1_sol = (v_c0 - c2 * x2_sol) / c1
    x0_reconstructed = np.array([i_L0, v_C0, x1_sol, x2_sol], dtype=float)
    xT_sim, d_sim = _simulate_one_period_verifier(cfg, p_start, x0_reconstructed)

    rel_phys_resid = float(np.linalg.norm(xT_sim - x0_reconstructed) / np.linalg.norm(x0_reconstructed))
    assert rel_phys_resid <= REL_TOL_PHYSICS, (
        f"{name}: independent one-period physics check failed: relative periodicity residual "
        f"{rel_phys_resid:.3e} > {REL_TOL_PHYSICS:g}"
    )
    rel_d_err = abs(d_sim - float(so["on_time_fraction"])) / float(so["on_time_fraction"])
    assert rel_d_err <= 2.0 * REL_TOL_ORBIT, (
        f"{name}: simulated on_time_fraction {d_sim:.7g} disagrees with reported "
        f"{so['on_time_fraction']:.7g} (rel_err={rel_d_err:.3e})"
    )


@pytest.mark.parametrize("case", CASES, ids=[c["name"] for c in CASES])
def test_first_stability_change(case: dict[str, Any]) -> None:
    """Verify first_stability_change classification, parameter value, and critical spectral quantities."""
    if not os.path.isfile(SUBMISSION):
        pytest.fail(f"{SUBMISSION} missing")
    name = case["name"]
    data = _validate_and_get_data(case, _run_case(case))
    fsc = data["first_stability_change"]
    ref_fsc = case["reference"]["first_stability_change"]

    if ref_fsc is None:
        assert fsc is None, f"{name}: expected first_stability_change=null, got {fsc!r}"
        return

    assert fsc is not None, f"{name}: expected first_stability_change object, got null"
    for key in ("direction", "mechanism", "border"):
        assert fsc[key] == ref_fsc[key], (
            f"{name}: first_stability_change.{key}={fsc[key]!r} != expected {ref_fsc[key]!r}"
        )

    p_hat = float(fsc["parameter_value"])
    p_ref = float(ref_fsc["parameter_value"])
    rel_p_err = abs(p_hat - p_ref) / abs(p_ref)
    assert rel_p_err <= REL_TOL_PARAM, (
        f"{name}: parameter_value reported {p_hat:.8g} vs ref {p_ref:.8g} "
        f"(rel_err={rel_p_err:.3e} > {REL_TOL_PARAM:g})"
    )

    if ref_fsc["mechanism"] == "border_collision":
        assert fsc["critical_multipliers"] is None, (
            f"{name}: critical_multipliers must be null for border_collision"
        )
        assert fsc["oscillation_frequency_hz"] is None, (
            f"{name}: oscillation_frequency_hz must be null for border_collision"
        )
        for rk in ("spectral_radius_before", "spectral_radius_after"):
            assert _is_finite_number(fsc[rk]), f"{name}: {rk} must be finite for border_collision"
            err_rho = abs(float(fsc[rk]) - float(ref_fsc[rk]))
            assert err_rho <= ABS_TOL_RHO, (
                f"{name}: {rk} reported {fsc[rk]} vs ref {ref_fsc[rk]} "
                f"(abs_err={err_rho:.3e} > {ABS_TOL_RHO:g})"
            )
    else:
        assert fsc["spectral_radius_before"] is None and fsc["spectral_radius_after"] is None, (
            f"{name}: spectral_radius_before/after must be null for smooth mechanism {ref_fsc['mechanism']}"
        )
        ref_cm = ref_fsc["critical_multipliers"]
        hat_cm = fsc["critical_multipliers"]
        assert isinstance(hat_cm, list) and len(hat_cm) == len(ref_cm), (
            f"{name}: critical_multipliers length {len(hat_cm) if isinstance(hat_cm, list) else None} "
            f"!= expected {len(ref_cm)}"
        )
        n_cm = len(ref_cm)
        cost_cm = np.zeros((n_cm, n_cm), dtype=float)
        for i in range(n_cm):
            assert isinstance(hat_cm[i], list) and len(hat_cm[i]) == 2, (
                f"{name}: invalid critical_multipliers[{i}]"
            )
            z_hat = complex(float(hat_cm[i][0]), float(hat_cm[i][1]))
            for j in range(n_cm):
                z_ref = complex(float(ref_cm[j][0]), float(ref_cm[j][1]))
                cost_cm[i, j] = abs(z_hat - z_ref)
        r_ind, c_ind = linear_sum_assignment(cost_cm)
        max_cm_err = float(max(cost_cm[i, j] for i, j in zip(r_ind, c_ind)))
        assert max_cm_err <= ABS_TOL_CRIT_MULT, (
            f"{name}: critical_multipliers error {max_cm_err:.3e} > {ABS_TOL_CRIT_MULT:g}"
        )

        if ref_fsc["mechanism"] == "neimark_sacker":
            assert _is_finite_number(fsc["oscillation_frequency_hz"]), (
                f"{name}: oscillation_frequency_hz must be finite for neimark_sacker"
            )
            f_hat = float(fsc["oscillation_frequency_hz"])
            f_ref = float(ref_fsc["oscillation_frequency_hz"])
            rel_f_err = abs(f_hat - f_ref) / abs(f_ref)
            assert rel_f_err <= REL_TOL_FREQ, (
                f"{name}: oscillation_frequency_hz reported {f_hat:.8g} vs ref {f_ref:.8g} "
                f"(rel_err={rel_f_err:.3e} > {REL_TOL_FREQ:g})"
            )
        else:
            assert fsc["oscillation_frequency_hz"] is None, (
                f"{name}: oscillation_frequency_hz must be null for {ref_fsc['mechanism']}"
            )
