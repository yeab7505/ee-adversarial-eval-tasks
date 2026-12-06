"""Verifier for impulse-front-time-envelope.

The submitted program runs once, as uid 65534 in a fresh directory, on six held-out generator cases whose
case names, shot names and shot order differ from the stored files. Every reported number is then checked
against this file's own DOP853 integration of the circuit equations stated in instruction.md.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

PROGRAM = Path(os.environ.get("TB_SUBMISSION", "/root/results/solve.py"))
TESTS = Path(os.environ.get("TB_TESTS_ROOT", "/tests"))
RECORDS = TESTS / "data" / "heldout_shot_records.json"
REFERENCE = TESTS / "data" / "reference_extremes.json"
NOBODY = 65534
RUN_LIMIT_S = 3600
SIZE_LIMIT = 16 * 1024 * 1024

# ---- numbers stated in instruction.md (README "Thresholds" gives the reasons) ----
INTEGRATION_ALLOWANCE_KV = 1e-6
SELF_TOL = {"peak_voltage_kv": 0.01, "front_time_us": 0.0005}
EXTREME_TOL = {"peak_voltage_kv": 0.05, "front_time_us": 0.002}
QUANT = ("peak_voltage_kv", "front_time_us")
RANGES = {"front_resistance_ohm": (20.0, 1000.0), "tail_resistance_ohm": (200.0, 8000.0),
          "load_capacitance_nf": (0.3, 5.0)}
TD_MIN_US = 0.01
T0_RANGE_US = (0.0, 0.2)
MODEL_KEYS = ("front_resistance_ohm", "tail_resistance_ohm", "load_capacitance_nf",
              "divider_response_time_us", "firing_delays_us")

# stored case -> name given to the program; shots are renamed and their order changed as listed
RUN_NAMES = {
    "gen_d_post_insulator": "bay_7_marx_1800kv",
    "gen_a_transformer_bushing": "bay_2_marx_1200kv",
    "gen_f_instrument_transformer": "bay_9_marx_900kv",
    "gen_c_cable_termination": "bay_4_marx_1000kv",
    "gen_b_gis_spacer": "bay_1_marx_1500kv",
    "gen_e_surge_arrester": "bay_5_marx_1600kv",
}
RUN_SHOTS = {
    "gen_a_transformer_bushing": {"s3": "shot_0412", "s1": "shot_0408", "s2": "shot_0410"},
    "gen_b_gis_spacer": {"s2": "cal_2", "s1": "cal_1"},
    "gen_c_cable_termination": {"s2": "plus_520", "s3": "minus_610", "s1": "minus_350"},
    "gen_d_post_insulator": {"s1": "r50", "s2": "r75"},
    "gen_e_surge_arrester": {"s2": "neg_a", "s1": "pos_a", "s3": "pos_b"},
    "gen_f_instrument_transformer": {"s2": "trial_b", "s1": "trial_a"},
}

_RESULT: dict[str, Any] | None = None
_FAILURE: str | None = None


# ------------------------------------------------------------------ running the program
def _demote() -> None:
    os.setsid()
    if os.environ.get("TB_ALLOW_CURRENT_UID") == "1":
        return
    os.setgroups([])
    os.setgid(NOBODY)
    os.setuid(NOBODY)
    if os.getuid() != NOBODY or os.geteuid() != NOBODY:
        os._exit(97)


def _nobody_procs() -> set[tuple[int, str]]:
    """Processes owned by `nobody`, as (pid, start time) so that a reused pid counts as a new process."""
    if os.getuid() != 0 or not Path("/proc").exists():
        return set()
    out = set()
    for p in os.listdir("/proc"):
        if p.isdigit():
            try:
                if os.stat(f"/proc/{p}").st_uid == NOBODY:
                    with open(f"/proc/{p}/stat", encoding="utf-8", errors="replace") as fh:
                        start = fh.read().rsplit(")", 1)[1].split()[19]
                    out.add((int(p), start))
            except (OSError, IndexError):
                pass
    return out


def _reap(before: set[tuple[int, str]]) -> None:
    """Kill only the `nobody` processes that were not running before the program started."""
    for _ in range(3):
        for pid, _start in _nobody_procs() - before:
            try:
                os.kill(pid, signal.SIGKILL)
            except OSError:
                pass


def _read_regular(path: Path, what: str) -> bytes:
    try:
        fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except FileNotFoundError:
        raise AssertionError(f"{what} {path} does not exist") from None
    except OSError as err:
        raise AssertionError(f"{what} {path} must be a regular file, not a symlink ({err.strerror})") from None
    try:
        info = os.fstat(fd)
        assert stat.S_ISREG(info.st_mode), f"{what} {path} must be a regular file"
        assert info.st_size <= SIZE_LIMIT, f"{what} {path} is larger than 16 MiB"
        with os.fdopen(fd, "rb", closefd=False) as fh:
            blob = fh.read(SIZE_LIMIT + 1)
    finally:
        os.close(fd)
    assert len(blob) <= SIZE_LIMIT, f"{what} {path} is larger than 16 MiB"
    return blob


def _stored() -> dict[str, Any]:
    with RECORDS.open(encoding="utf-8") as fh:
        return json.load(fh)


def _program_input() -> dict[str, Any]:
    st = _stored()
    cases = {}
    for orig, run in RUN_NAMES.items():
        c = st["cases"][orig]
        cases[run] = {**{k: v for k, v in c.items() if k != "shots"},
                      "shots": {new: c["shots"][old] for old, new in RUN_SHOTS[orig].items()}}
    return {"reading_error_bound_kv": st["reading_error_bound_kv"], "cases": cases}


def _no_duplicates(pairs):
    keys = [k for k, _ in pairs]
    if len(keys) != len(set(keys)):
        raise ValueError(f"duplicate key in OUTPUT.json: {sorted(k for k in set(keys) if keys.count(k) > 1)}")
    return dict(pairs)


def _bad_constant(name):
    raise ValueError(f"OUTPUT.json contains {name}, which is not a finite JSON number")


def _execute() -> dict[str, Any]:
    work = Path(tempfile.mkdtemp(prefix="impulse_run_"))
    os.chmod(work, 0o755)
    outdir = work / "out"
    outdir.mkdir()
    os.chmod(outdir, 0o777)
    try:
        (work / "solve.py").write_bytes(_read_regular(PROGRAM, "submitted program"))
        inp = work / "input.json"
        inp.write_text(json.dumps(_program_input()), encoding="utf-8")
        os.chmod(work / "solve.py", 0o644)
        os.chmod(inp, 0o644)
        outp = outdir / "output.json"
        env = {"PATH": os.environ.get("PATH", "/usr/local/bin:/usr/bin:/bin"), "HOME": str(outdir),
               "LANG": "C.UTF-8", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
               "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
        err = tempfile.TemporaryFile()
        before = _nobody_procs()
        t0 = time.monotonic()
        proc = subprocess.Popen([sys.executable, str(work / "solve.py"), str(inp), str(outp)], cwd=work, env=env,
                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=err,
                                preexec_fn=_demote)
        try:
            proc.wait(timeout=RUN_LIMIT_S)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                pass
            _reap(before)
            proc.wait()
            raise AssertionError(f"the program did not exit within {RUN_LIMIT_S} s") from None
        took = time.monotonic() - t0
        time.sleep(2)
        lingering = bool(_nobody_procs() - before)
        _reap(before)
        err.seek(max(0, err.seek(0, os.SEEK_END) - 4096))
        tail = err.read(4096).decode(errors="replace")
        err.close()
        assert proc.returncode == 0, f"the program exited with status {proc.returncode}: {tail[-800:]}"
        assert not lingering, "a process started by the program was still running 2 s after it exited"
        print(f"program run took {took:.1f} s")
        text = _read_regular(outp, "OUTPUT.json").decode("utf-8")
        return json.loads(text, object_pairs_hook=_no_duplicates, parse_constant=_bad_constant)
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _output() -> dict[str, Any]:
    global _RESULT, _FAILURE
    if _FAILURE is not None:
        raise AssertionError(f"the program run failed: {_FAILURE}")
    if _RESULT is None:
        try:
            _RESULT = _execute()
        except Exception as exc:
            _FAILURE = f"{type(exc).__name__}: {exc}"
            raise AssertionError(_FAILURE) from None
    return _RESULT


# ------------------------------------------------------------------ verifier physics (DOP853)
def _rhs(rs: float, rp: float, cb: float, cg: float, td: float | None):
    k = 1000.0  # 1/(ohm nF) in 1/us

    def f(_t, x):
        vg, u = x[0], x[1]
        dvg = -k * vg / (rp * cg) - k * (vg - u) / (rs * cg)
        du = k * (vg - u) / (rs * cb)
        if td is None:
            return [dvg, du]
        return [dvg, du, (u - x[2]) / td]
    return f


def _divider_record(times: np.ndarray, m: dict[str, float], cg: float, u0: float, t0: float) -> np.ndarray:
    out = np.zeros(times.size)
    after = times > t0
    if not np.any(after):
        return out
    te = times[after]
    sol = solve_ivp(_rhs(m["rs"], m["rp"], m["cb"], cg, m["td"]), (t0, float(te[-1])), [u0, 0.0, 0.0],
                    t_eval=te, method="DOP853", rtol=1e-11, atol=1e-10)
    assert sol.success, "verifier integration failed"
    out[after] = sol.y[2]
    return out


def _next_test(m: dict[str, float], case: dict[str, Any]) -> tuple[float, float]:
    cg = case["generator_capacitance_nf"]
    nt = case["next_test"]
    f = _rhs(m["rs"], m["rp"], m["cb"] + nt["added_load_capacitance_nf"], cg, None)
    peak_event = lambda t, x: x[0] - x[1]
    peak_event.terminal, peak_event.direction = True, -1
    sol = solve_ivp(f, (0.0, 200.0), [nt["charging_voltage_kv"], 0.0], method="DOP853", rtol=1e-12, atol=1e-10,
                    events=peak_event)
    assert sol.success and sol.t_events[0].size, "verifier: no voltage peak found"
    tp, pk = float(sol.t_events[0][0]), float(sol.y_events[0][0][1])
    e30 = lambda t, x: x[1] - 0.3 * pk
    e90 = lambda t, x: x[1] - 0.9 * pk
    e30.direction = e90.direction = 1
    s2 = solve_ivp(f, (0.0, tp), [nt["charging_voltage_kv"], 0.0], method="DOP853", rtol=1e-12, atol=1e-10,
                   events=[e30, e90])
    assert s2.success and s2.t_events[0].size and s2.t_events[1].size, "verifier: front crossings not found"
    return pk, 1.67 * (float(s2.t_events[1][0]) - float(s2.t_events[0][0]))


# ------------------------------------------------------------------ parsing and checks
def _num(v: Any) -> bool:
    return type(v) in (int, float) and math.isfinite(float(v))


def _td_max(case: dict[str, Any]) -> float:
    d = case["divider"]
    return d["hv_arm_resistance_kohm"] * d["max_stray_capacitance_pf"] / 6.0 * 1e-3


def _model(entry: Any, case: dict[str, Any], shots: list[str], where: str) -> dict[str, Any]:
    assert isinstance(entry, dict) and set(entry) == set(MODEL_KEYS), f"{where} must hold exactly {list(MODEL_KEYS)}"
    for k in MODEL_KEYS[:4]:
        assert _num(entry[k]), f"{where}.{k} must be a finite number, got {entry[k]!r}"
    for k, (lo, hi) in RANGES.items():
        assert lo < entry[k] < hi, f"{where}.{k} = {entry[k]} is outside ({lo}, {hi})"
    tdmax = _td_max(case)
    td = entry["divider_response_time_us"]
    assert TD_MIN_US < td < tdmax, f"{where}.divider_response_time_us = {td} is outside ({TD_MIN_US}, {tdmax:.6g})"
    fd = entry["firing_delays_us"]
    assert isinstance(fd, dict) and set(fd) == set(shots), f"{where}.firing_delays_us must have exactly the keys {shots}"
    for s in shots:
        assert _num(fd[s]), f"{where}.firing_delays_us.{s} must be a finite number"
        assert T0_RANGE_US[0] < fd[s] < T0_RANGE_US[1], f"{where}.firing_delays_us.{s} = {fd[s]} is outside {T0_RANGE_US}"
    return {"rs": float(entry["front_resistance_ohm"]), "rp": float(entry["tail_resistance_ohm"]),
            "cb": float(entry["load_capacitance_nf"]), "td": float(td), "t0": {s: float(fd[s]) for s in shots}}


def _contract(res: Any) -> None:
    inp = _program_input()["cases"]
    assert isinstance(res, dict) and set(res) == set(inp), f"top-level keys must be exactly {sorted(inp)}, got {sorted(res) if isinstance(res, dict) else type(res).__name__}"
    for n, case in inp.items():
        shots = list(case["shots"])
        c = res[n]
        assert isinstance(c, dict) and set(c) == {"best_model", "forecast", "forecast_bounds"}, (
            f"{n} must hold exactly best_model, forecast and forecast_bounds")
        _model(c["best_model"], case, shots, f"{n}.best_model")
        fc = c["forecast"]
        assert isinstance(fc, dict) and set(fc) == set(QUANT), f"{n}.forecast must hold exactly {list(QUANT)}"
        assert all(_num(fc[q]) for q in QUANT), f"{n}.forecast values must be finite numbers"
        fb = c["forecast_bounds"]
        assert isinstance(fb, dict) and set(fb) == set(QUANT), f"{n}.forecast_bounds must hold exactly {list(QUANT)}"
        for q in QUANT:
            b = fb[q]
            assert isinstance(b, dict) and set(b) == {"lower", "upper"}, f"{n}.forecast_bounds.{q} needs lower and upper only"
            for side in ("lower", "upper"):
                e = b[side]
                assert isinstance(e, dict) and set(e) == {"value", "model"}, f"{n}.forecast_bounds.{q}.{side} needs value and model only"
                assert _num(e["value"]), f"{n}.forecast_bounds.{q}.{side}.value must be a finite number"
                _model(e["model"], case, shots, f"{n}.forecast_bounds.{q}.{side}.model")
            assert b["lower"]["value"] <= b["upper"]["value"], (
                f"{n}.forecast_bounds.{q}: lower.value {b['lower']['value']} exceeds upper.value {b['upper']['value']}")


_CACHE: dict[str, Any] = {}


def _worst_misfit(case: dict[str, Any], m: dict[str, Any]) -> tuple[float, str]:
    key = "fit" + json.dumps([case["generator_capacitance_nf"], m], sort_keys=True)
    if key not in _CACHE:
        worst, where = 0.0, ""
        for s, shot in case["shots"].items():
            a = np.asarray(shot["samples"], float)
            r = np.abs(_divider_record(a[:, 0], m, case["generator_capacitance_nf"], shot["charging_voltage_kv"], m["t0"][s]) - a[:, 1])
            j = int(np.argmax(r))
            if r[j] > worst:
                worst, where = float(r[j]), f"shot {s} at t = {a[j, 0]} us"
        _CACHE[key] = (worst, where)
    return _CACHE[key]


def _exact(case: dict[str, Any], m: dict[str, Any]) -> tuple[float, float]:
    key = "fc" + json.dumps([case["generator_capacitance_nf"], case["next_test"], m], sort_keys=True)
    if key not in _CACHE:
        _CACHE[key] = _next_test(m, case)
    return _CACHE[key]


def _bound(res: dict[str, Any]) -> float:
    return _program_input()["reading_error_bound_kv"] + INTEGRATION_ALLOWANCE_KV


# ------------------------------------------------------------------ tests
# Each test checks every case and reports every failing case, not only the first one.
def _report(fails: list[str]) -> None:
    assert not fails, f"{len(fails)} failure(s):\n" + "\n".join(fails)


def test_output_contract():
    """Every input case and shot is present with exactly the stated keys, finite numbers inside the open ranges, and lower.value <= upper.value.

    The program is run once first (copied to a fresh directory, as `nobody`, minimal environment, 3600 s
    limit); a non-zero exit status, a timeout or a process it started still running 2 s after it exits fails
    here and in every test below. A contract defect stops the check at the first one found (later fields
    cannot be read reliably); every accuracy test below calls the same check first, so a contract defect
    fails them with this message."""
    _contract(_output())


def test_best_model_fits_every_reading():
    """For every case, best_model reproduces every reading of every shot within the reading error bound (0.5 kV + 1e-6 kV), i.e. it lies in S."""
    res = _output()
    _contract(res)
    fails = []
    for n, case in _program_input()["cases"].items():
        m = _model(res[n]["best_model"], case, list(case["shots"]), n)
        worst, where = _worst_misfit(case, m)
        if worst > _bound(res):
            fails.append(f"{n} best_model misses a reading by {worst:.6f} kV ({where}); allowed {_bound(res):.6f} kV")
    _report(fails)


def test_forecast_matches_best_model():
    """For every case, both forecast values equal the verifier's DOP853 next-test values for best_model within 0.01 kV and 0.0005 us."""
    res = _output()
    _contract(res)
    fails = []
    for n, case in _program_input()["cases"].items():
        m = _model(res[n]["best_model"], case, list(case["shots"]), n)
        for q, v in zip(QUANT, _exact(case, m)):
            got = res[n]["forecast"][q]
            if abs(got - v) > SELF_TOL[q]:
                fails.append(f"{n} forecast.{q} = {got:.6f} but best_model gives {v:.6f} (tolerance {SELF_TOL[q]})")
    _report(fails)


def test_bound_models_are_in_S_and_match_values():
    """For every case, each of the four bound models lies in S and its DOP853 next-test value equals the reported value within 0.01 kV / 0.0005 us."""
    res = _output()
    _contract(res)
    fails = []
    for n, case in _program_input()["cases"].items():
        shots = list(case["shots"])
        for qi, q in enumerate(QUANT):
            for side in ("lower", "upper"):
                e = res[n]["forecast_bounds"][q][side]
                m = _model(e["model"], case, shots, n)
                worst, where = _worst_misfit(case, m)
                if worst > _bound(res):
                    fails.append(f"{n} {q}.{side} model misses a reading by {worst:.6f} kV ({where}), so it is not in S; "
                                 f"allowed {_bound(res):.6f} kV")
                v = _exact(case, m)[qi]
                if abs(v - e["value"]) > SELF_TOL[q]:
                    fails.append(f"{n} {q}.{side}: reported {e['value']:.6f}, its model gives {v:.6f} (tolerance {SELF_TOL[q]})")
    _report(fails)


def test_bounds_reach_best_known_extremes():
    """For every case, the upper (lower) bound model's value is no less (no more) than the best-known largest (smallest) value over S minus (plus) 0.05 kV for the peak and 0.002 us for the front time."""
    res = _output()
    _contract(res)
    with REFERENCE.open(encoding="utf-8") as fh:
        ref = json.load(fh)
    inp = _program_input()["cases"]
    fails = []
    for orig, n in RUN_NAMES.items():
        case = inp[n]
        shots = list(case["shots"])
        for qi, q in enumerate(QUANT):
            tol = EXTREME_TOL[q]
            for side in ("lower", "upper"):
                m = _model(res[n]["forecast_bounds"][q][side]["model"], case, shots, n)
                v = _exact(case, m)[qi]
                target = ref[orig][q][side]["value"]
                if side == "upper" and v < target - tol:
                    fails.append(f"{n} {q}: the upper bound model gives {v:.6f}, below the best-known largest value over S "
                                 f"{target:.6f} by {target - v:.6f} (tolerance {tol})")
                if side == "lower" and v > target + tol:
                    fails.append(f"{n} {q}: the lower bound model gives {v:.6f}, above the best-known smallest value over S "
                                 f"{target:.6f} by {v - target:.6f} (tolerance {tol})")
    _report(fails)
