"""Independent verifier for interarea-swing-rocof-bounds."""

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
from scipy.linalg import expm


SUBMISSION = Path(os.environ.get("TB_SUBMISSION", "/root/results/solve.py"))
TESTS = Path(os.environ.get("TB_TESTS_ROOT", "/tests"))
HELDOUT = TESTS / "verification" / "heldout.json"
REFERENCE = TESTS / "verification" / "reference_bounds.json"
NOBODY = 65534
WALL_SEC = 7200
MAX_SUBMISSION_BYTES = 16 * 1024 * 1024   # a single Python source file; far above any real solver
MAX_OUTPUT_BYTES = 16 * 1024 * 1024       # the full output contract is about 30 kB
STDERR_TAIL_BYTES = 4096                  # stderr tail quoted when the program exits nonzero
COEFF_KEY = "synchronizing_coefficient_mw_per_rad"
SYSTEM_KEYS = {COEFF_KEY, "rocof_peak_hz_per_s", "certified_bounds"}
COEFF_RANGE = (40.0, 40000.0)             # 40 < K_l < 40000 MW/rad for every tie

# Acceptance limits (see README "Threshold rationale and measured results").
# The stated measurement-error bound: |G_meas - G| <= ERR_REL |G_meas| + ERR_ABS (mHz/MW) for every
# probing frequency.
ERR_REL, ERR_ABS = 0.003, 2.0e-5
# Calibration of the point estimate, on the normalised errors |G_meas - G| / bound: with the true
# system they are the measurement errors alone (uniform in the error disc: RMS about 0.69 of the
# bound, largest below 0.97), and so are those of every exact twin. Limits: RMS 0.9 and largest 1.5.
CAL_RMS, CAL_MAX = 0.9, 1.5
# Self-consistency of the reported RoCoF peaks: within 0.1 % of the verifier's value for the
# reported coefficients (a twentieth of the 2 % extreme tolerance).
SELF_CONSISTENCY_REL = 0.001
# Witnesses must lie in S itself; 1e-6 of the bound covers rounding only.
WITNESS_TOL = 1e-6
# Reported value vs. the verifier's value for its witness: 0.1 %.
WITNESS_VALUE_REL = 0.001
# Extremes over S: 2 % of the reference extreme, capped at a fifth of the width of the area's
# reference interval [inf, sup] over S, so a value from the middle of the interval cannot pass, and
# never below 0.001 Hz/s, a tenth of the 0.01 Hz/s setting resolution of RoCoF relays.
EXTREME_REL_TOL = 0.02
BOUND_WIDTH_FRACTION = 0.2
EXTREME_ABS_FLOOR = 0.001

# Input order and names intentionally differ from verifier-only construction keys.
RUN_ORDER = ("ia_lot_27", "ia_lot_14", "ia_lot_33")
RUN_NAMES = {
    "ia_lot_27": "grid_c",
    "ia_lot_14": "grid_a",
    "ia_lot_33": "grid_b",
}
_CACHED: dict[str, dict[str, Any]] | None = None
_RUN_FAILURE: str | None = None

def _is_number(value: Any) -> bool:
    return type(value) in (int, float) and math.isfinite(float(value))


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    seen: set[str] = set()
    for key, _ in pairs:
        if key in seen:
            raise ValueError(f"duplicate JSON key {key!r}")
        seen.add(key)
    return dict(pairs)


def _reject_constant(name: str) -> Any:
    raise ValueError(f"non-JSON constant {name}")


def _strict_json(text: str) -> Any:
    """JSON parse that rejects duplicate keys and the non-JSON constants NaN and Infinity."""
    return json.loads(text, object_pairs_hook=_reject_duplicate_keys, parse_constant=_reject_constant)


def _load(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as stream:
        return json.load(stream)


def _drop_privileges() -> None:
    os.setsid()
    # Local isolated sandboxes sometimes expose uid 0 without CAP_SETGID.
    # The verifier never sets this switch: its submissions always run as nobody.
    if os.environ.get("TB_ALLOW_CURRENT_UID") == "1":
        return
    if os.getuid() == 0:
        os.setgroups([])
        os.setgid(NOBODY)
        os.setuid(NOBODY)


def _kill_sandbox_user() -> None:
    """Ensure no child process survives one program invocation."""
    if os.getuid() != 0 or not Path("/proc").exists():
        return
    for _ in range(3):
        for pid in filter(str.isdigit, os.listdir("/proc")):
            try:
                if os.stat(f"/proc/{pid}").st_uid == NOBODY:
                    os.kill(int(pid), signal.SIGKILL)
            except OSError:
                pass


def _sandbox_user_pids() -> set[int]:
    """Live (non-zombie) processes of the unprivileged user."""
    pids = set()
    if os.getuid() != 0 or not Path("/proc").exists():
        return pids
    for pid in filter(str.isdigit, os.listdir("/proc")):
        try:
            if os.stat(f"/proc/{pid}").st_uid != NOBODY:
                continue
            with open(f"/proc/{pid}/stat", "rb") as stream:
                state = stream.read(4096).rsplit(b")", 1)[1].split()[0]
            if state != b"Z":
                pids.add(int(pid))
        except (OSError, IndexError):
            pass
    return pids


# A child may still be closing down for a moment after the program exits (for example a
# multiprocessing helper); one still alive 2 s later, or at the wall-time limit, breaks the
# requirement that every child process finishes within the limit.
CHILD_GRACE_SEC = 2.0


# The program may write only in the directory containing OUTPUT.json and in /tmp. Everything
# else the unprivileged user could create, change or delete (entries owned by it, and entries
# writable by its group or by everyone) is made read-only to it for the duration of the run (see
# _write_protect), so a write there fails at once, even one that is undone before exit. The run
# is not compared before and after: on the evaluation hosts, other processes and the uid mapping
# of the sandbox change shared entries such as /var/tmp, /run/lock and /dev/mqueue by themselves.
# /proc and /sys are kernel views; of /dev only the writable shared-memory and message-queue
# mounts hold files.
SCAN_SKIP = ("/proc", "/sys", "/tmp", "/dev")
SCAN_EXTRA = ("/dev/shm", "/dev/mqueue")


def _sandbox_writable_entries() -> list[str]:
    entries: list[str] = []

    def visit(path: str) -> None:
        try:
            info = os.lstat(path)
        except OSError:
            return
        if info.st_uid == NOBODY or info.st_mode & 0o002 or (info.st_gid == NOBODY and info.st_mode & 0o020):
            entries.append(path)

    roots = ["/"] + [extra for extra in SCAN_EXTRA if os.path.isdir(extra)]
    for root in roots:
        for directory, subdirectories, files in os.walk(root, followlinks=False):
            if root == "/":
                subdirectories[:] = [d for d in subdirectories
                                     if os.path.join(directory, d) not in SCAN_SKIP]
            visit(directory)
            for name in files + [d for d in subdirectories if os.path.islink(os.path.join(directory, d))]:
                visit(os.path.join(directory, name))
    return entries


def _write_protect(entries: list[str]) -> list[tuple[str, int, int, int]]:
    """Make every entry the sandbox user could modify read-only to it; return what to restore.

    Entries owned by uid 65534 are handed to root, and the group and world write bits are
    cleared. Symlinks are skipped: their own mode is never used, and their directory is locked.
    An entry the host does not let root change (for example a mount owned by an unmapped uid)
    is left as it is instead of stopping the run."""
    changed = []
    for path in entries:
        try:
            info = os.lstat(path)
        except OSError:
            continue
        if stat.S_ISLNK(info.st_mode):
            continue
        changed.append((path, info.st_uid, info.st_gid, stat.S_IMODE(info.st_mode)))
        if info.st_uid == NOBODY:
            try:
                os.chown(path, 0, info.st_gid)
            except OSError:
                pass
        try:
            os.chmod(path, stat.S_IMODE(info.st_mode) & ~0o022)
        except OSError:
            pass
    return changed


def _restore(changed: list[tuple[str, int, int, int]]) -> None:
    """Undo _write_protect; a failed chown must not skip the chmod."""
    for path, uid, gid, mode in changed:
        try:
            info = os.lstat(path)
        except OSError:
            continue
        if (info.st_uid, info.st_gid) != (uid, gid):
            try:
                os.chown(path, uid, gid)
            except OSError:
                pass
        if stat.S_IMODE(info.st_mode) != mode:
            try:
                os.chmod(path, mode)
            except OSError:
                pass


def _read_regular_file(path: Path, limit: int, label: str) -> bytes:
    """Read a file only if it is a regular, non-symlink file of at most `limit` bytes.

    The path is checked with lstat first, then opened with O_NOFOLLOW and O_NONBLOCK and checked
    again with fstat before any read, so a symlink, FIFO, device or directory is rejected at once
    instead of blocking the verifier (for the submitted program, before its wall-time limit
    starts)."""
    try:
        before = os.lstat(path)
    except FileNotFoundError:
        raise AssertionError(f"missing {label} {path}") from None
    assert stat.S_ISREG(before.st_mode), f"{label} {path} must be a regular non-symlink file"
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except FileNotFoundError:
        raise AssertionError(f"missing {label} {path}") from None
    except OSError as error:
        raise AssertionError(f"{label} {path} must be a regular non-symlink file ({error.strerror})") from None
    try:
        info = os.fstat(descriptor)
        assert stat.S_ISREG(info.st_mode), f"{label} {path} must be a regular non-symlink file"
        assert info.st_size <= limit, f"{label} {path} is {info.st_size} bytes; the limit is {limit} bytes"
        with os.fdopen(descriptor, "rb", closefd=False) as stream:
            data = stream.read(limit + 1)
    finally:
        os.close(descriptor)
    assert len(data) <= limit, f"{label} {path} exceeds {limit} bytes"
    return data


def _run_submission() -> dict[str, Any]:
    work = Path(tempfile.mkdtemp(prefix="swing_submission_"))
    os.chmod(work, 0o755)
    out_dir = work / "out"
    out_dir.mkdir()
    os.chmod(out_dir, 0o777)
    try:
        (work / "solve.py").write_bytes(_read_regular_file(SUBMISSION, MAX_SUBMISSION_BYTES, "declared artifact"))
        raw_units = _load(HELDOUT)["systems"]
        candidate_input = {"systems": {RUN_NAMES[name]: raw_units[name] for name in RUN_ORDER}}
        input_path = work / "input.json"
        output_path = out_dir / "output.json"
        input_path.write_text(json.dumps(candidate_input), encoding="utf-8")
        os.chmod(work / "solve.py", 0o644)
        os.chmod(input_path, 0o644)
        environment = {
            "PATH": os.environ.get("PATH", "/usr/local/bin:/usr/bin:/bin"),
            "HOME": str(out_dir),
            "LANG": "C.UTF-8",
            "PYTHONDONTWRITEBYTECODE": "1",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
        }
        error_file = tempfile.TemporaryFile()
        # Local in-process runs as the current user skip the protection; the verifier always runs as root.
        scan = os.getuid() == 0 and os.environ.get("TB_ALLOW_CURRENT_UID") != "1"
        protected = _write_protect(_sandbox_writable_entries()) if scan else []
        before = _sandbox_user_pids()
        survivors: set[int] = set()
        try:
            process = subprocess.Popen(
                [sys.executable, str(work / "solve.py"), str(input_path), str(output_path)],
                cwd=work,
                env=environment,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=error_file,
                preexec_fn=_drop_privileges,
            )
            started = time.monotonic()
            try:
                process.wait(timeout=WALL_SEC)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except OSError:
                    pass
                _kill_sandbox_user()
                process.wait()
                raise AssertionError(f"submitted program exceeded {WALL_SEC} seconds")
            deadline = time.monotonic() + min(CHILD_GRACE_SEC, max(0.0, WALL_SEC - (time.monotonic() - started)))
            while True:
                survivors = _sandbox_user_pids() - before
                if not survivors or time.monotonic() >= deadline:
                    break
                time.sleep(0.1)
            _kill_sandbox_user()
        finally:
            _restore(protected)
        elapsed = time.monotonic() - started
        # Only the tail of stderr is kept: the program may have written an arbitrary amount.
        error_file.seek(max(0, error_file.seek(0, os.SEEK_END) - STDERR_TAIL_BYTES))
        stderr = error_file.read(STDERR_TAIL_BYTES).decode(errors="replace")
        error_file.close()
        assert process.returncode == 0, f"submitted program exited with {process.returncode}: {stderr[-1000:]}"
        assert not survivors, (
            f"{len(survivors)} child process(es) of the submitted program were still running "
            f"{CHILD_GRACE_SEC:.0f} s after it exited (all must finish within the {WALL_SEC} s limit)"
        )
        raw = _read_regular_file(output_path, MAX_OUTPUT_BYTES, "OUTPUT.json")
        try:
            results = _strict_json(raw.decode("utf-8"))
        except (UnicodeDecodeError, ValueError) as error:
            raise AssertionError(f"OUTPUT.json is not one strict UTF-8 JSON document: {error}") from None
        print(f"submission wall time {elapsed:.1f}s (limit {WALL_SEC}s)")
        return results
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _results() -> dict[str, dict[str, Any]]:
    """Run the submitted program exactly once per verifier session.

    A failed run (timeout, nonzero exit, missing or invalid output) is cached too, so every
    later test fails with the same message instead of running the program again; the
    verifier therefore never spends more than one wall-time limit on the program."""
    global _CACHED, _RUN_FAILURE
    if _RUN_FAILURE is not None:
        raise AssertionError(f"submitted program run failed: {_RUN_FAILURE}")
    if _CACHED is None:
        try:
            _CACHED = _run_submission()
        except Exception as error:
            _RUN_FAILURE = f"{type(error).__name__}: {error}"
            raise
    _assert_contract(_CACHED)
    return _CACHED


class _System:
    """Physical data of one power system from the input record."""

    def __init__(self, record: dict[str, Any]) -> None:
        self.record = record
        self.n = int(record["area_count"])
        self.inertia = np.array([float(v) for v in record["inertia_mws2_per_rad"]])
        self.ties = [(int(t["from_area"]), int(t["to_area"])) for t in record["ties"]]
        self.alpha = float(record["damping_per_inertia_per_s"])
        probing = record["probing"]
        self.a, self.b = int(probing["injection_area"]), int(probing["pmu_area"])
        self.freq = np.array([float(f) for f in probing["frequency_hz"]])
        self.meas = np.array([complex(float(p[0]), float(p[1])) for p in probing["response_mhz_per_mw"]])
        trip = record["trip"]
        self.c, self.dp = int(trip["area"]), float(trip["power_mw"])
        self.window = float(trip["rocof_window_s"])
        self.times = np.array([float(t) for t in trip["report_time_s"]])


def _coefficients(values: Any, system: _System, label: str) -> np.ndarray:
    assert isinstance(values, list) and len(values) == len(system.ties) and all(_is_number(v) for v in values), (
        f"{label} must be a list of {len(system.ties)} finite JSON numbers")
    k = np.array([float(v) for v in values])
    assert np.all((k > COEFF_RANGE[0]) & (k < COEFF_RANGE[1])), (
        f"{label} violates the stated range ({COEFF_RANGE[0]} < K < {COEFF_RANGE[1]} MW/rad)")
    return k


def _laplacian(k: np.ndarray, system: _System) -> np.ndarray:
    lap = np.zeros((system.n, system.n))
    for value, (i, j) in zip(k, system.ties):
        lap[i, i] += value
        lap[j, j] += value
        lap[i, j] -= value
        lap[j, i] -= value
    return lap


def _normalised_errors(k: np.ndarray, system: _System) -> np.ndarray:
    """|G_meas - G| / (ERR_REL |G_meas| + ERR_ABS) at every probing frequency, G from a nodal solve."""
    lap = _laplacian(k, system)
    model = np.empty(len(system.freq), complex)
    unit = np.zeros(system.n)
    unit[system.a] = 1.0
    for idx, f in enumerate(system.freq):
        s = 2j * math.pi * f
        y = (s * s + system.alpha * s) * np.diag(system.inertia) + lap
        model[idx] = 1e3 * s / (2 * math.pi) * np.linalg.solve(y, unit)[system.b]
    errors = np.abs(system.meas - model) / (ERR_REL * np.abs(system.meas) + ERR_ABS)
    assert np.all(np.isfinite(errors)), "verifier response is non-finite"
    return errors


def _rocof_peaks(k: np.ndarray, system: _System) -> np.ndarray:
    """Peak |f_i(t) - f_i(t - T_W)| / T_W over the report times, from the state-space step response.

    State x = (delta, omega); after the step loss at t = 0, x(t) is the top-right block of
    expm([[A, B], [0, 0]] t) with A = [[0, I], [-M^-1 L, -alpha I]] and B = (0, -dP e_c / M_c)."""
    n = system.n
    aug = np.zeros((2 * n + 1, 2 * n + 1))
    aug[:n, n:2 * n] = np.eye(n)
    aug[n:2 * n, :n] = -_laplacian(k, system) / system.inertia[:, None]
    aug[n:2 * n, n:2 * n] = -system.alpha * np.eye(n)
    aug[n + system.c, 2 * n] = -system.dp / system.inertia[system.c]

    def frequency(t: float) -> np.ndarray:
        if t <= 0.0:
            return np.zeros(n)
        return expm(aug * t)[n:2 * n, 2 * n] / (2 * math.pi)

    peaks = np.zeros(n)
    for t in system.times:
        rate = (frequency(float(t)) - frequency(float(t) - system.window)) / system.window
        peaks = np.maximum(peaks, np.abs(rate))
    assert np.all(np.isfinite(peaks)), "verifier RoCoF peak is non-finite"
    return peaks


def _witness(entry: Any, system: _System, label: str) -> tuple[float, np.ndarray]:
    assert isinstance(entry, dict) and set(entry) == {"value", COEFF_KEY}, (
        f"{label} must contain exactly value and {COEFF_KEY}")
    assert _is_number(entry["value"]), f"{label}.value must be a finite JSON number"
    return float(entry["value"]), _coefficients(entry[COEFF_KEY], system, f"{label}.{COEFF_KEY}")


def _area_keys(system: _System) -> list[str]:
    return [str(i) for i in range(system.n)]


def _assert_contract(results: dict[str, Any]) -> None:
    expected = set(RUN_NAMES.values())
    heldout = _load(HELDOUT)["systems"]
    assert isinstance(results, dict) and set(results) == expected, f"top-level keys must be exactly {sorted(expected)}"
    for original in RUN_ORDER:
        name = RUN_NAMES[original]
        system = _System(heldout[original])
        out = results[name]
        assert isinstance(out, dict) and set(out) == SYSTEM_KEYS, f"{name} must contain exactly {sorted(SYSTEM_KEYS)}"
        _coefficients(out[COEFF_KEY], system, f"{name}.{COEFF_KEY}")
        peaks = out["rocof_peak_hz_per_s"]
        assert isinstance(peaks, list) and len(peaks) == system.n and all(_is_number(v) for v in peaks), (
            f"{name}.rocof_peak_hz_per_s must be a list of {system.n} finite JSON numbers")
        bounds = out["certified_bounds"]
        keys = _area_keys(system)
        assert isinstance(bounds, dict) and set(bounds) == set(keys), (
            f"{name}.certified_bounds must contain exactly the keys {keys}")
        for key in keys:
            entry = bounds[key]
            assert isinstance(entry, dict) and set(entry) == {"lower", "upper"}, (
                f"{name}.certified_bounds.{key} must contain exactly lower and upper")
            low, _ = _witness(entry["lower"], system, f"{name}.certified_bounds.{key}.lower")
            high, _ = _witness(entry["upper"], system, f"{name}.certified_bounds.{key}.upper")
            assert low <= high, f"{name}.certified_bounds.{key}: lower.value {low} exceeds upper.value {high}"


def test_output_contract() -> None:
    """The submitted program exits 0 within the wall-time limit and writes a regular (non-symlink)
    OUTPUT.json whose top-level keys are exactly the renamed private system names, each with exactly
    the stated keys: 17 in-range synchronising coefficients, ten finite RoCoF peaks, and a lower and
    an upper certified bound for every area, each with a finite value and an in-range witness."""
    _assert_contract(_results())


def test_calibration_reproduction() -> None:
    """The reported coefficients reproduce every private probing response: the normalised complex
    errors |G_meas - G| / bound have an RMS of at most CAL_RMS and a largest value of at most CAL_MAX."""
    results = _results()
    heldout = _load(HELDOUT)["systems"]
    for original in RUN_ORDER:
        system = _System(heldout[original])
        k = _coefficients(results[RUN_NAMES[original]][COEFF_KEY], system, original)
        errors = _normalised_errors(k, system)
        rms, worst = float(np.sqrt(np.mean(errors ** 2))), float(errors.max())
        assert rms <= CAL_RMS, f"{original} normalised error RMS {rms:.4f} exceeds {CAL_RMS}"
        assert worst <= CAL_MAX, f"{original} largest normalised error {worst:.4f} exceeds {CAL_MAX}"


def test_rocof_peaks_are_self_consistent() -> None:
    """The reported RoCoF peaks agree with the verifier's values for the reported coefficients, each
    within SELF_CONSISTENCY_REL of the verifier's value."""
    results = _results()
    heldout = _load(HELDOUT)["systems"]
    for original in RUN_ORDER:
        system = _System(heldout[original])
        out = results[RUN_NAMES[original]]
        expected = _rocof_peaks(_coefficients(out[COEFF_KEY], system, original), system)
        reported = np.asarray(out["rocof_peak_hz_per_s"], float)
        worst = int(np.argmax(np.abs(reported - expected) / expected))
        assert abs(reported[worst] - expected[worst]) <= SELF_CONSISTENCY_REL * expected[worst], (
            f"{original} area {worst} RoCoF peak {reported[worst]:.6g} Hz/s differs from the reported "
            f"coefficients' value {expected[worst]:.6g} Hz/s")


def test_witnesses_lie_in_feasible_set() -> None:
    """Each of the 20 certified values per system is attained by its witness: the witness reproduces
    every probing reading within the stated error bound (+ WITNESS_TOL of the bound for rounding), and
    the verifier's RoCoF peak for the witness equals the reported value within WITNESS_VALUE_REL."""
    results = _results()
    heldout = _load(HELDOUT)["systems"]
    for original in RUN_ORDER:
        system = _System(heldout[original])
        bounds = results[RUN_NAMES[original]]["certified_bounds"]
        for key in _area_keys(system):
            for side in ("lower", "upper"):
                value, k = _witness(bounds[key][side], system, f"{original}.{key}.{side}")
                errors = _normalised_errors(k, system)
                assert float(errors.max()) <= 1.0 + WITNESS_TOL, (
                    f"{original} area {key} {side} witness misfits a reading by {errors.max():.7f} of its error bound")
                attained = float(_rocof_peaks(k, system)[int(key)])
                assert abs(attained - value) <= WITNESS_VALUE_REL * abs(attained), (
                    f"{original} area {key} {side} value {value:.6g} Hz/s differs from its witness ({attained:.6g} Hz/s)")


def test_bounds_reach_feasible_extremes() -> None:
    """The witnesses reach the infimum and supremum over the feasible set, computed offline over every
    system on the tie pattern that reproduces the probing response (tests/provenance/reference_bounds.py).
    The verifier recomputes each witness's own value and uses that, not the reported number: the upper
    witness reaches at least sup - tol and the lower witness at most inf + tol, with
    tol = max(min(EXTREME_REL_TOL * extreme, BOUND_WIDTH_FRACTION * (sup - inf)), EXTREME_ABS_FLOOR)."""
    results = _results()
    reference = _load(REFERENCE)["systems"]
    heldout = _load(HELDOUT)["systems"]
    for original in RUN_ORDER:
        system = _System(heldout[original])
        bounds, ref = results[RUN_NAMES[original]]["certified_bounds"], reference[original]
        for key in _area_keys(system):
            sup, inf = float(ref[key]["sup"]), float(ref[key]["inf"])
            width = BOUND_WIDTH_FRACTION * (sup - inf)
            _, k_up = _witness(bounds[key]["upper"], system, f"{original}.{key}.upper")
            _, k_low = _witness(bounds[key]["lower"], system, f"{original}.{key}.lower")
            tol_up = max(min(EXTREME_REL_TOL * sup, width), EXTREME_ABS_FLOOR)
            tol_low = max(min(EXTREME_REL_TOL * inf, width), EXTREME_ABS_FLOOR)
            up = float(_rocof_peaks(k_up, system)[int(key)])
            low = float(_rocof_peaks(k_low, system)[int(key)])
            assert up >= sup - tol_up, (
                f"{original} area {key}: its upper witness reaches {up:.5f} Hz/s, short of the feasible "
                f"supremum {sup:.5f} Hz/s by more than {tol_up:.5f} Hz/s")
            assert low <= inf + tol_low, (
                f"{original} area {key}: its lower witness gives {low:.5f} Hz/s, above the feasible "
                f"infimum {inf:.5f} Hz/s by more than {tol_low:.5f} Hz/s")


def _run_without_pytest() -> None:
    """Local smoke-run entry point when pytest is not installed."""
    test_output_contract()
    test_calibration_reproduction()
    test_rocof_peaks_are_self_consistent()
    test_witnesses_lie_in_feasible_set()
    test_bounds_reach_feasible_extremes()
    print("all standalone verifier checks passed")


if __name__ == "__main__":
    _run_without_pytest()
