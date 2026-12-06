"""Checks for the SRAM column read-failure program.

The submitted program is run once on the three columns of tests/verification/heldout.json (renamed and reordered),
under the conditions stated in the instruction.  Its output is then compared with the reference probabilities and
minimum norms in tests/verification/reference_bounds.json, and every reported design point is re-evaluated with this
file's own model: per-cell leakage sums, a DOP853 time integration of both bitlines, and a Brent solve for the
internal node voltage (the reference solution uses a dt/dV quadrature and bisection instead).
"""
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

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import ndtri

# ----------------------------------------------------------------------------------------------------------------
# Constants (each value is quoted in README.md, section "Threshold rationale and measured results").
WALL_SEC = 3600                      # program wall-clock limit stated in the instruction
MAX_SUBMISSION_BYTES = 16 * 1024 * 1024
MAX_OUTPUT_BYTES = 16 * 1024 * 1024
STDERR_TAIL_BYTES = 4096
BETA_EQ_TOL = 0.01                   # |beta_eq(P_hat) - beta_eq(P_ref)|: the 0.01 sigma accuracy target of high-sigma
                                     # yield analysis; reference routes agree within 0.0017 sigma, oracle within 0.0017
WITNESS_MARGIN_V = 1e-6              # a design point may sit on the failure boundary within 1 microvolt
NORM_REL_TOL = 1e-6                  # reported beta must equal the Euclidean norm of the reported design point
MIN_NORM_REL_TOL = 0.002             # |z| <= beta_star (1 + 0.002); every other local minimum is >= 1 % higher
RUN_ORDER = ["col_lot_02", "col_lot_03", "col_lot_01"]
RUN_NAMES = {"col_lot_01": "column_m", "col_lot_02": "column_k", "col_lot_03": "column_t"}
KB = 1.380649e-23
QE = 1.602176634e-19

HERE = os.environ.get("TB_TESTS_ROOT", os.path.dirname(os.path.abspath(__file__)))
SUBMISSION = os.environ.get("TB_SUBMISSION", "/root/results/solve.py")
ALLOW_CURRENT_UID = os.environ.get("TB_ALLOW_CURRENT_UID") == "1"
NOBODY = 65534

_RUN_RESULT = None
_RUN_FAILURE = None


# ----------------------------------------------------------------------------------------------------------------
# Strict JSON
def _no_duplicates(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"duplicate key {k!r}")
        out[k] = v
    return out


def _bad_constant(name):
    raise ValueError(f"non-finite constant {name}")


def _strict_loads(text):
    return json.loads(text, object_pairs_hook=_no_duplicates, parse_constant=_bad_constant)


def _is_number(x):
    return type(x) in (int, float) and math.isfinite(x)


def _load(name):
    with open(os.path.join(HERE, "verification", name), encoding="utf-8") as fh:
        return json.load(fh)


# ----------------------------------------------------------------------------------------------------------------
# Safe read of a regular file
def _safe_read(path, limit):
    st = os.lstat(path)
    if not stat.S_ISREG(st.st_mode):
        raise AssertionError(f"{path} is not a regular file")
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    try:
        st2 = os.fstat(fd)
        if not stat.S_ISREG(st2.st_mode):
            raise AssertionError(f"{path} is not a regular file")
        if st2.st_size > limit:
            raise AssertionError(f"{path} is larger than {limit} bytes")
        chunks, total = [], 0
        while True:
            b = os.read(fd, 1 << 20)
            if not b:
                break
            total += len(b)
            if total > limit:
                raise AssertionError(f"{path} is larger than {limit} bytes")
            chunks.append(b)
        return b"".join(chunks)
    finally:
        os.close(fd)


# ----------------------------------------------------------------------------------------------------------------
# Running the program
_SKIP_TREES = ("/proc", "/sys", "/dev", "/tmp")
_SCAN_DEV = ("/dev/shm", "/dev/mqueue")


def _write_protect():
    """Make every path the unprivileged user could modify (outside /tmp, /proc, /sys, /dev) root-owned and not
    group/other writable for the duration of the run.  Returns the list of changes to undo."""
    changes = []

    def fix(p):
        try:
            st = os.lstat(p)
        except OSError:
            return
        if stat.S_ISLNK(st.st_mode):
            return
        writable = st.st_uid == NOBODY or st.st_gid == NOBODY or st.st_mode & (stat.S_IWGRP | stat.S_IWOTH)
        if not writable:
            return
        changes.append((p, st.st_uid, st.st_gid, stat.S_IMODE(st.st_mode)))
        try:
            os.chown(p, 0, 0, follow_symlinks=False)
        except OSError:
            pass
        try:
            os.chmod(p, stat.S_IMODE(st.st_mode) & ~(stat.S_IWGRP | stat.S_IWOTH))
        except OSError:
            pass

    def walk(top):
        for dp, dn, fn in os.walk(top, followlinks=False):
            if any(dp == s or dp.startswith(s + "/") for s in _SKIP_TREES) and not any(
                    dp == d or dp.startswith(d + "/") for d in _SCAN_DEV):
                dn[:] = []
                continue
            fix(dp)
            for f in fn:
                fix(os.path.join(dp, f))
            dn[:] = [d for d in dn if not any(os.path.join(dp, d) == s for s in _SKIP_TREES)
                     or any(os.path.join(dp, d) == s or s.startswith(os.path.join(dp, d) + "/") for s in _SCAN_DEV)]

    walk("/")
    for d in _SCAN_DEV:
        if os.path.isdir(d):
            walk(d)
    return changes


def _restore(changes):
    for p, uid, gid, mode in reversed(changes):
        try:
            os.chown(p, uid, gid, follow_symlinks=False)
        except OSError:
            pass
        try:
            os.chmod(p, mode)
        except OSError:
            pass


def _uid_pids(uid):
    pids = set()
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open(f"/proc/{d}/status") as fh:
                txt = fh.read()
        except OSError:
            continue
        state = uid_ok = None
        for line in txt.splitlines():
            if line.startswith("State:"):
                state = line.split()[1]
            if line.startswith("Uid:"):
                uid_ok = int(line.split()[1]) == uid
        if uid_ok and state != "Z":
            pids.add(int(d))
    return pids


def _kill_uid(uid):
    for pid in _uid_pids(uid):
        try:
            os.kill(pid, signal.SIGKILL)
        except OSError:
            pass


def _run_submission():
    """Run the program once; cache the parsed output or the failure message."""
    global _RUN_RESULT, _RUN_FAILURE
    if _RUN_RESULT is not None:
        return _RUN_RESULT
    if _RUN_FAILURE is not None:
        raise AssertionError(_RUN_FAILURE)
    try:
        _RUN_RESULT = _run_once()
        return _RUN_RESULT
    except AssertionError as e:
        _RUN_FAILURE = str(e)
        raise


def _run_once():
    code = _safe_read(SUBMISSION, MAX_SUBMISSION_BYTES)
    held = _load("heldout.json")["columns"]
    inp = {"columns": {RUN_NAMES[k]: held[k] for k in RUN_ORDER}}
    use_nobody = os.geteuid() == 0 and not ALLOW_CURRENT_UID
    work = tempfile.mkdtemp(prefix="sram_run_")
    os.chmod(work, 0o755)
    prog = os.path.join(work, "solve.py")
    with open(prog, "wb") as fh:
        fh.write(code)
    os.chmod(prog, 0o644)
    in_path = os.path.join(work, "input.json")
    with open(in_path, "w", encoding="utf-8") as fh:
        json.dump(inp, fh)
    os.chmod(in_path, 0o644)
    out_dir = os.path.join(work, "out")
    os.mkdir(out_dir)
    os.chmod(out_dir, 0o777)
    out_path = os.path.join(out_dir, "OUTPUT.json")
    env = {"PATH": "/usr/local/bin:/usr/bin:/bin", "LANG": "C.UTF-8", "HOME": out_dir, "PYTHONDONTWRITEBYTECODE": "1",
           "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
    err_fd, err_path = tempfile.mkstemp(prefix="sram_err_")

    def demote():
        os.setsid()
        if use_nobody:
            os.setgroups([])
            os.setgid(NOBODY)
            os.setuid(NOBODY)

    before = _uid_pids(NOBODY) if use_nobody else set()
    changes = _write_protect() if use_nobody else []
    try:
        t0 = time.time()
        proc = subprocess.Popen(["python3", prog, in_path, out_path], cwd=work, env=env, stdin=subprocess.DEVNULL,
                                stdout=subprocess.DEVNULL, stderr=err_fd, preexec_fn=demote, close_fds=True)
        try:
            rc = proc.wait(timeout=WALL_SEC)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                pass
            if use_nobody:
                _kill_uid(NOBODY)
            proc.wait()
            raise AssertionError(f"the program did not finish within {WALL_SEC} s")
        elapsed = time.time() - t0
        leftover = set()
        if use_nobody:
            deadline = time.time() + 2.0
            while time.time() < deadline:
                leftover = _uid_pids(NOBODY) - before
                if not leftover:
                    break
                time.sleep(0.1)
            if leftover:
                _kill_uid(NOBODY)
        else:
            try:
                os.killpg(proc.pid, 0)
                time.sleep(2.0)
                os.killpg(proc.pid, 0)
                leftover = {proc.pid}
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                pass
    finally:
        _restore(changes)
    os.close(err_fd)
    with open(err_path, "rb") as fh:
        fh.seek(0, os.SEEK_END)
        size = fh.tell()
        fh.seek(max(0, size - STDERR_TAIL_BYTES))
        tail = fh.read().decode("utf-8", "replace")
    os.unlink(err_path)
    if rc != 0:
        raise AssertionError(f"the program exited with status {rc}; stderr tail:\n{tail}")
    if leftover:
        raise AssertionError(f"processes started by the program were still running 2 s after it exited: {sorted(leftover)}")
    entries = sorted(os.listdir(out_dir))
    if entries != ["OUTPUT.json"]:
        raise AssertionError(f"the output directory must contain exactly OUTPUT.json, found {entries}")
    raw = _safe_read(out_path, MAX_OUTPUT_BYTES)
    try:
        out = _strict_loads(raw.decode("utf-8"))
    except (ValueError, UnicodeDecodeError) as e:
        raise AssertionError(f"OUTPUT.json is not strict JSON: {e}")
    shutil.rmtree(work, ignore_errors=True)
    return {"output": out, "input": inp, "elapsed": elapsed}


# ----------------------------------------------------------------------------------------------------------------
# The verifier's own column model
def _ekv(vgs, vds, vth, beta, n, vt):
    a = (vgs - vth) / (2.0 * n * vt)
    b = (vgs - vth - n * vds) / (2.0 * n * vt)
    return 2.0 * n * beta * vt * vt * (math.log1p(math.exp(a)) ** 2 if a < 30 else (a + math.log1p(math.exp(-a))) ** 2) \
        - 2.0 * n * beta * vt * vt * (math.log1p(math.exp(b)) ** 2 if b < 30 else (b + math.log1p(math.exp(-b))) ** 2)


class _Col:
    def __init__(self, c):
        self.VDD = c["supply_voltage_V"]
        self.vt = KB * c["temperature_K"] / QE
        self.n = c["slope_factor"]
        self.eta = c["dibl_coefficient"]
        self.vn = c["nmos_vth0_V"]
        self.vp = c["pmos_vth0_V"]
        self.b = c["beta_A_per_V2"]
        self.s = c["sigma_vth_V"]
        self.C = c["bitline_capacitance_F"]
        self.bits = list(c["stored_bits"])
        self.i = c["selected_cell"]
        self.N = len(self.bits)
        self.others = [j for j in range(self.N) if j != self.i]
        self.sD = 1.0 if self.bits[self.i] == 0 else -1.0
        self.cm = list(c["sense_amplifier"]["coefficients"])
        self.sm = list(c["sense_amplifier"]["sigma_vth_V"])
        self.Vres = c["resolution_margin_V"]
        self.IS = 2.0 * self.n * self.b["access"] * self.vt ** 2

    def vq(self, vd, za, zp):
        def f(x):
            iax = _ekv(self.VDD - x, vd - x, self.vn + self.s["access"] * za - self.eta * (vd - x), self.b["access"], self.n, self.vt)
            ipd = _ekv(self.VDD, x, self.vn + self.s["pull_down"] * zp - self.eta * x, self.b["pull_down"], self.n, self.vt)
            return iax - ipd
        return brentq(f, 0.0, vd, xtol=1e-15, rtol=1e-14, maxiter=200)

    def icell(self, vd, za, zp):
        if vd <= 0:
            return 0.0
        x = self.vq(vd, za, zp)
        return _ekv(self.VDD, x, self.vn + self.s["pull_down"] * zp - self.eta * x, self.b["pull_down"], self.n, self.vt)

    def leak(self, z, V):
        """Off-state current of one unselected access transistor with mismatch z, drain at V, source at 0 V."""
        if V <= 0:
            return 0.0
        vth = self.vn + self.s["access"] * z - self.eta * V
        return self.IS * math.exp(-vth / (self.n * self.vt)) * (1.0 - math.exp(-V / self.vt))

    def vm(self, zu, zd):
        def f(v):
            ip = _ekv(self.VDD - v, self.VDD - v, self.vp + self.s["pull_up"] * zu - self.eta * (self.VDD - v), self.b["pull_up"], self.n, self.vt)
            idn = _ekv(v, v, self.vn + self.s["pull_down"] * zd - self.eta * v, self.b["pull_down"], self.n, self.vt)
            return idn - ip
        return brentq(f, 0.0, self.VDD, xtol=1e-15, rtol=1e-14, maxiter=200)

    def access_margin(self, dp, t_ns):
        sel = dp["selected_cell"]
        za, zp = sel["access_0"], sel["pull_down_0"]
        unsel = dp["unselected_access"]
        same = [z for j, z in zip(self.others, unsel) if self.bits[j] == self.bits[self.i]]
        opp = [z for j, z in zip(self.others, unsel) if self.bits[j] != self.bits[self.i]]

        def rhs(t, y):
            vd, vr = min(max(y[0], 0.0), self.VDD), min(max(y[1], 0.0), self.VDD)
            ld = math.fsum(self.leak(z, vd) for z in same)
            lr = math.fsum(self.leak(z, vr) for z in opp)
            return [-(self.icell(vd, za, zp) + ld) / self.C, -lr / self.C]
        sol = solve_ivp(rhs, (0.0, t_ns * 1e-9), [self.VDD, self.VDD], method="DOP853", rtol=1e-11, atol=1e-14)
        vd, vr = sol.y[0, -1], sol.y[1, -1]
        vos = math.fsum(c * s * z for c, s, z in zip(self.cm, self.sm, dp["sense_amplifier"]))
        return (vr - vd) - (self.Vres + self.sD * vos)

    def upset_margin(self, dp):
        sel = dp["selected_cell"]
        return self.vm(sel["pull_up_1"], sel["pull_down_1"]) - self.vq(self.VDD, sel["access_0"], sel["pull_down_0"])


def _norm(dp):
    sel = dp["selected_cell"]
    v = [sel["access_0"], sel["pull_down_0"], sel["pull_up_1"], sel["pull_down_1"]] + list(dp["unselected_access"]) + list(dp["sense_amplifier"])
    return math.sqrt(math.fsum(x * x for x in v))


def _beta_eq(p):
    return float(-ndtri(p))


def _columns():
    run = _run_submission()
    held = _load("heldout.json")["columns"]
    ref = _load("reference_bounds.json")["cases"]
    return run["output"], [(RUN_NAMES[k], held[k], ref[k]) for k in RUN_ORDER]


def _check_dp(name, field, dp, c):
    n_un = len(c["stored_bits"]) - 1
    n_sa = len(c["sense_amplifier"]["coefficients"])
    assert isinstance(dp, dict) and set(dp) == {"selected_cell", "unselected_access", "sense_amplifier"}, \
        f"{name} {field}.design_point: keys must be selected_cell, unselected_access, sense_amplifier, found {sorted(dp) if isinstance(dp, dict) else type(dp).__name__}"
    sel = dp["selected_cell"]
    assert isinstance(sel, dict) and set(sel) == {"access_0", "pull_down_0", "pull_up_1", "pull_down_1"}, \
        f"{name} {field}.design_point.selected_cell: keys must be access_0, pull_down_0, pull_up_1, pull_down_1"
    for k, v in sel.items():
        assert _is_number(v), f"{name} {field}.design_point.selected_cell.{k}: expected a finite number, found {v!r}"
    for key, n in (("unselected_access", n_un), ("sense_amplifier", n_sa)):
        lst = dp[key]
        assert isinstance(lst, list) and len(lst) == n, \
            f"{name} {field}.design_point.{key}: expected a list of {n} numbers, found {type(lst).__name__} of length {len(lst) if isinstance(lst, list) else '-'}"
        for j, v in enumerate(lst):
            assert _is_number(v), f"{name} {field}.design_point.{key}[{j}]: expected a finite number, found {v!r}"


def _iter_events(out, cases):
    for name, c, r in cases:
        col = out[name]
        for j, (a, ra) in enumerate(zip(col["read_access"], r["read_access"])):
            yield name, c, f"read_access[{j}]", a, ra, c["sense_times_ns"][j]
        yield name, c, "read_upset", col["read_upset"], r["read_upset"], None


# ----------------------------------------------------------------------------------------------------------------
def test_output_contract():
    """The output has exactly the stated keys, list lengths, order and finite numbers."""
    out, cases = _columns()
    assert isinstance(out, dict), f"top level: expected an object, found {type(out).__name__}"
    names = sorted(n for n, _, _ in cases)
    assert sorted(out) == names, f"top level: expected keys {names}, found {sorted(out)}"
    for name, c, _ in cases:
        col = out[name]
        assert isinstance(col, dict) and set(col) == {"read_access", "read_upset"}, \
            f"{name}: keys must be exactly read_access and read_upset, found {sorted(col) if isinstance(col, dict) else type(col).__name__}"
        ra = col["read_access"]
        assert isinstance(ra, list) and len(ra) == 3, f"{name}.read_access: expected a list of 3 objects"
        for j, e in enumerate(ra):
            assert isinstance(e, dict) and set(e) == {"sense_time_ns", "probability", "beta", "design_point"}, \
                f"{name}.read_access[{j}]: keys must be sense_time_ns, probability, beta, design_point"
            assert _is_number(e["sense_time_ns"]) and abs(e["sense_time_ns"] - c["sense_times_ns"][j]) <= 1e-9 * c["sense_times_ns"][j], \
                f"{name}.read_access[{j}].sense_time_ns: expected {c['sense_times_ns'][j]}, found {e['sense_time_ns']!r}"
            assert _is_number(e["probability"]) and 0 < e["probability"] < 1, \
                f"{name}.read_access[{j}].probability: expected a number in (0, 1), found {e['probability']!r}"
            assert _is_number(e["beta"]) and e["beta"] > 0, f"{name}.read_access[{j}].beta: expected a positive number, found {e['beta']!r}"
            _check_dp(name, f"read_access[{j}]", e["design_point"], c)
        e = col["read_upset"]
        assert isinstance(e, dict) and set(e) == {"probability", "beta", "design_point"}, \
            f"{name}.read_upset: keys must be probability, beta, design_point"
        assert _is_number(e["probability"]) and 0 < e["probability"] < 1, \
            f"{name}.read_upset.probability: expected a number in (0, 1), found {e['probability']!r}"
        assert _is_number(e["beta"]) and e["beta"] > 0, f"{name}.read_upset.beta: expected a positive number, found {e['beta']!r}"
        _check_dp(name, "read_upset", e["design_point"], c)


def test_design_points_lie_in_failure_sets():
    """Every design point lies in its failure set (within 1 microvolt) and its norm equals the reported beta."""
    test_output_contract()
    out, cases = _columns()
    for name, c, field, e, r, t_ns in _iter_events(out, cases):
        col = _Col(c)
        dp = e["design_point"]
        nrm = _norm(dp)
        assert abs(nrm - e["beta"]) <= NORM_REL_TOL * e["beta"], \
            f"{name} {field}: beta must equal the design-point norm within {NORM_REL_TOL:g} relative; norm {nrm:.9g}, beta {e['beta']:.9g}"
        m = col.access_margin(dp, t_ns) if t_ns is not None else col.upset_margin(dp)
        assert m <= WITNESS_MARGIN_V, \
            f"{name} {field}: design point is outside the failure set; margin expected <= {WITNESS_MARGIN_V:g} V, found {m:.3e} V"


def test_design_points_have_minimum_norm():
    """Every design point has a norm within 0.2 % of the smallest norm over its failure set."""
    test_output_contract()
    out, cases = _columns()
    for name, c, field, e, r, t_ns in _iter_events(out, cases):
        nrm = _norm(e["design_point"])
        lim = r["beta_star"] * (1 + MIN_NORM_REL_TOL)
        assert nrm <= lim, \
            f"{name} {field}: design-point norm expected <= {lim:.6f} (minimum {r['beta_star']:.6f} + {MIN_NORM_REL_TOL:.1%}), found {nrm:.6f}"


def test_read_access_probabilities():
    """Every read-access probability is within 0.01 of the reference in equivalent sigma."""
    test_output_contract()
    out, cases = _columns()
    for name, c, field, e, r, t_ns in _iter_events(out, cases):
        if t_ns is None:
            continue
        be = _beta_eq(e["probability"])
        assert abs(be - r["beta_eq"]) <= BETA_EQ_TOL, \
            f"{name} {field}: equivalent sigma expected {r['beta_eq']:.4f} +- {BETA_EQ_TOL} (P = {r['probability']:.4e}), found {be:.4f} (P = {e['probability']:.4e})"


def test_read_upset_probabilities():
    """Every read-upset probability is within 0.01 of the reference in equivalent sigma."""
    test_output_contract()
    out, cases = _columns()
    for name, c, field, e, r, t_ns in _iter_events(out, cases):
        if t_ns is not None:
            continue
        be = _beta_eq(e["probability"])
        assert abs(be - r["beta_eq"]) <= BETA_EQ_TOL, \
            f"{name} {field}: equivalent sigma expected {r['beta_eq']:.4f} +- {BETA_EQ_TOL} (P = {r['probability']:.4e}), found {be:.4f} (P = {e['probability']:.4e})"


def _run_without_pytest():
    ok = True
    for f in (test_output_contract, test_design_points_lie_in_failure_sets, test_design_points_have_minimum_norm,
              test_read_access_probabilities, test_read_upset_probabilities):
        try:
            f()
            print("PASSED", f.__name__)
        except AssertionError as e:
            ok = False
            print("FAILED", f.__name__, str(e)[:2000])
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if _run_without_pytest() else 1)
