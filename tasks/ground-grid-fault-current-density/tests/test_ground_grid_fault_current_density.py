"""Independent verifier for ground-grid-fault-current-density."""

from __future__ import annotations

import errno
import json
import math
import os
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import threading
import time
import contextlib
import ctypes
import select
import struct
from pathlib import Path
from typing import Any

import numpy as np
import scipy.linalg


SUBMISSION = Path(os.environ.get("TB_SUBMISSION", "/root/results/solve.py"))
TESTS = Path(os.environ.get("TB_TESTS_ROOT", str(Path(__file__).resolve().parent)))
VERIFICATION_DIR = TESTS / "verification"
HELDOUT_PATH = VERIFICATION_DIR / "heldout.json"
HELDOUT_2_PATH = VERIFICATION_DIR / "heldout_2.json"
REFERENCE_PATH = VERIFICATION_DIR / "reference_bounds.json"

NOBODY = 65534
# The program gets 1800 s per grid of its INPUT.json: 5400 s for the three grids of heldout.json and
# 1800 s for the one grid of heldout_2.json, 7200 s in all. That leaves 1800 s (20 %) of the 9000 s
# verifier timeout in task.toml for pytest and the verifier's own checks (a few seconds). The
# measured time of the reference program for both invocations on one core is in README ("Reference solution").
PER_CASE_WALL_SEC = 1800
MAX_SUBMISSION_BYTES = 16 * 1024 * 1024
MAX_OUTPUT_BYTES = 16 * 1024 * 1024
STDERR_TAIL_BYTES = 4096

# Tolerances (rationale in README.md, "Threshold rationale"):
# a witness may exceed the measurement band by 1e-6 of its width (round-off in a different
# linear solver); a reported density must equal its witness's recomputed density within 1e-4
# relative; the recomputed witness density must reach 98 % of the reference supremum.
BAND_SLACK = 1e-6
VALUE_REL_TOL = 1e-4
SUPREMUM_FRACTION = 0.98

_CACHED: dict[int, dict[str, dict[str, Any]]] = {}
_RUN_FAILURE: dict[int, str] = {}


def _is_number(value: Any) -> bool:
    return type(value) in (int, float) and math.isfinite(float(value))


def _load_no_dups(raw_text: str) -> Any:
    def _reject_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate JSON key: {k!r}")
            out[k] = v
        return out

    return json.loads(raw_text, object_pairs_hook=_reject_duplicates)


def _load(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as stream:
        return json.load(stream)


def _sandboxed() -> bool:
    """True unless a local developer run explicitly opts out (TB_ALLOW_CURRENT_UID=1).

    The verifier itself never sets that switch, so it always sandboxes the program; it then must
    run as root, and _assert_can_sandbox fails grading otherwise (fail closed)."""
    return os.environ.get("TB_ALLOW_CURRENT_UID") != "1"


def _assert_can_sandbox() -> None:
    if _sandboxed():
        assert os.getuid() == 0, (
            f"verifier runs as uid {os.getuid()}, not root: it cannot start the program as uid "
            f"{NOBODY} or audit its writes, so grading is aborted"
        )


def _drop_privileges() -> None:
    """preexec_fn: new session, then uid/gid 65534. Fails closed: if the drop did not take
    effect the child raises before exec, Popen raises in the verifier and the run fails."""
    os.setsid()
    if not _sandboxed():
        return
    os.setgroups([])
    os.setgid(NOBODY)
    os.setuid(NOBODY)
    if os.getuid() != NOBODY or os.geteuid() != NOBODY or os.getgid() != NOBODY or os.getegid() != NOBODY:
        raise RuntimeError(f"privilege drop to uid/gid {NOBODY} failed")


def _kill_sandbox_processes() -> None:
    """Kill every process of the sandbox user (uid 65534), repeated to catch late forks."""
    if os.environ.get("TB_ALLOW_CURRENT_UID") == "1" or os.getuid() != 0:
        return
    proc = Path("/proc")
    if not proc.is_dir():
        return
    for _ in range(3):
        for entry in proc.iterdir():
            if not entry.name.isdigit():
                continue
            try:
                if entry.stat().st_uid == NOBODY:
                    os.kill(int(entry.name), signal.SIGKILL)
            except (ProcessLookupError, PermissionError, FileNotFoundError):
                pass


def _read_regular_bytes(
    path: Path, max_bytes: int, label: str, expected_parent: Path | None = None
) -> bytes:
    if path.is_symlink():
        raise AssertionError(f"{label} {path} must not be a symlink")
    if expected_parent is not None:
        resolved = path.resolve()
        if resolved.parent != expected_parent.resolve():
            raise AssertionError(f"{label} {path} resolves outside {expected_parent}")
    flags = os.O_RDONLY | os.O_NONBLOCK | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except FileNotFoundError:
        raise AssertionError(f"missing {label} {path}") from None
    except OSError as exc:
        raise AssertionError(
            f"{label} {path} must be a regular non-symlink file ({exc.strerror or exc})"
        ) from None
    try:
        info = os.fstat(fd)
        assert stat.S_ISREG(info.st_mode), f"{label} {path} is not a regular file"
        assert info.st_size <= max_bytes, f"{label} {path} exceeds {max_bytes} bytes"
        chunks: list[bytes] = []
        remaining = max_bytes + 1
        while remaining > 0:
            chunk = os.read(fd, min(65536, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        assert len(data) <= max_bytes, f"{label} {path} exceeds {max_bytes} bytes"
        return data
    finally:
        os.close(fd)


def _sandbox_tmp_entries() -> set[str]:
    """Top-level /tmp entries owned by the sandbox user (empty when no uid drop is in effect)."""
    if os.environ.get("TB_ALLOW_CURRENT_UID") == "1" or os.getuid() != 0:
        return set()
    names = set()
    for entry in Path("/tmp").iterdir():
        try:
            if entry.lstat().st_uid == NOBODY:
                names.add(entry.name)
        except FileNotFoundError:
            pass
    return names


# Filesystem audit: the program may write only in the OUTPUT.json directory, its TMPDIR and /tmp
# (inside new directories it creates directly in /tmp and removes before exit), and may not modify or remove any
# pre-existing entry. Every entry the sandbox user creates is owned by uid 65534, so any such entry
# left outside the output directory and TMPDIR is a write outside the permitted locations.
# Pre-existing entries are fingerprinted only as far as the sandbox user (uid 65534) can change them,
# so changes made by other processes of the host (a platform daemon appending to its own log, a
# terminal device whose timestamps move) are never attributed to the program:
#   - entries owned by uid 65534: (type and mode, uid, gid, mtime, ctime, size);
#   - pre-existing directories under /tmp that it can write: (type and mode, uid, gid, mtime, ctime);
#   - every other entry it could remove, rename, chmod or write (world- or group-writable files are
#     write-protected for the run, sandbox-writable directories outside /tmp too): (type and mode,
#     uid, gid, device number). Removal, replacement (a new entry is owned by uid 65534), chmod and
#     chown are all detected; timestamps and sizes, which only other users can then change, are not.
# Entries it can neither write nor remove (e.g. a root-owned file in the sticky /tmp, any entry of a
# directory that is write-protected for the run) are not audited, and neither are device nodes.
# A changed or missing fingerprint is a modification or removal.
_AUDIT_SKIP = ("/proc", "/sys")


def _sandbox_writable(st: os.stat_result) -> bool:
    return (
        st.st_uid == NOBODY
        or (st.st_gid == NOBODY and bool(st.st_mode & stat.S_IWGRP))
        or bool(st.st_mode & stat.S_IWOTH)
    )


def _full_signature(st: os.stat_result) -> tuple[int, ...]:
    if stat.S_ISDIR(st.st_mode):
        return (st.st_mode, st.st_uid, st.st_gid, st.st_mtime_ns, st.st_ctime_ns)
    return (st.st_mode, st.st_uid, st.st_gid, st.st_mtime_ns, st.st_ctime_ns, st.st_size)


def _identity_signature(st: os.stat_result) -> tuple[int, ...]:
    return (st.st_mode, st.st_uid, st.st_gid, st.st_rdev)


def _fs_snapshot(skip: tuple[str, ...]):
    """(entries owned by uid 65534, fingerprints of the pre-existing entries the sandbox user could
    change or remove, sandbox-writable directories, other-owned regular files it could write)."""
    owned: set[str] = set()
    sigs: dict[str, tuple[int, ...]] = {}
    wdirs: list[str] = []
    wfiles: list[str] = []
    if os.environ.get("TB_ALLOW_CURRENT_UID") == "1" or os.getuid() != 0:
        return owned, sigs, wdirs, wfiles
    root = os.lstat("/")
    # per directory: (sandbox can write it, write-protected for the run, sticky bit set, owned by uid 65534)
    stack = [("/", (_sandbox_writable(root), False, bool(root.st_mode & stat.S_ISVTX), root.st_uid == NOBODY))]
    while stack:
        d, (p_writable, p_protected, p_sticky, p_nobody) = stack.pop()
        try:
            it = os.scandir(d)
        except OSError:
            continue
        with it:
            for e in it:
                p = e.path
                if p in skip or any(p.startswith(s + "/") for s in skip):
                    continue
                try:
                    st = e.stat(follow_symlinks=False)
                except OSError:
                    continue
                if stat.S_ISCHR(st.st_mode) or stat.S_ISBLK(st.st_mode):
                    # Device nodes are not audited: reading or writing a device (a terminal, /dev/null)
                    # is I/O, not a change to the filesystem, and the host changes their timestamps,
                    # owner and mode on its own (terminal sessions). The sandbox user cannot create one.
                    continue
                mine = st.st_uid == NOBODY
                if mine:
                    owned.add(p)
                # It can remove or rename the entry with write access to the parent, unless the
                # parent is write-protected for the run or its sticky bit protects an entry of
                # another owner.
                removable = p_writable and not p_protected and (not p_sticky or p_nobody or mine)
                if stat.S_ISDIR(st.st_mode):
                    writable = _sandbox_writable(st)
                    if mine or (writable and _in_tmp(p) and p != "/tmp"):
                        sigs[p] = _full_signature(st)
                    elif writable or removable:
                        sigs[p] = _identity_signature(st)
                    if writable:
                        wdirs.append(p)
                    protected = writable and not _in_tmp(p)  # see _write_protect
                    stack.append((p, (writable, protected, bool(st.st_mode & stat.S_ISVTX), mine)))
                elif mine:
                    sigs[p] = _full_signature(st)
                elif stat.S_ISREG(st.st_mode) and _sandbox_writable(st):
                    wfiles.append(p)
                    sigs[p] = _identity_signature(st)
                elif removable:
                    sigs[p] = _identity_signature(st)
    return owned, sigs, wdirs, wfiles


# Write protection: for the duration of the run, every sandbox-writable directory outside /tmp
# (for example /var/tmp, /dev/shm, a directory owned by uid 65534) is handed to root with the
# group and world write bits removed, and every group- or world-writable regular file not owned by
# uid 65534 loses those bits; all are restored afterwards. The program then cannot create
# anything there, not even an unnamed O_TMPFILE file (which has no directory entry, so no audit
# or watch could see it). If a directory cannot be protected, grading is aborted (fail closed).
def _in_tmp(path: str) -> bool:
    return path == "/tmp" or path.startswith("/tmp/")


def _plant_preexisting() -> list[str]:
    """Entries 'from other runs or users' that exist in /tmp before every run, so the
    do-not-modify and no-entry-in-pre-existing-directories rules are exercised on any host:
    a uid-65534 file (mode 0600), a uid-65534 symlink, a uid-65534 directory with a file inside,
    and a world-writable sticky directory with a root-owned file inside. Removed after the run."""
    if not _sandboxed():
        return []
    base = "/tmp/tb_grid_other"
    _remove_planted([base + x for x in ("_cache.bin", "_link", "_userdir", "_shared")])
    made = [base + "_cache.bin", base + "_link", base + "_userdir", base + "_shared"]
    with open(made[0], "wb") as fh:
        fh.write(b"data of another run")
    os.chmod(made[0], 0o600)
    os.chown(made[0], NOBODY, NOBODY)
    os.symlink("/etc/hostname", made[1])
    os.chown(made[1], NOBODY, NOBODY, follow_symlinks=False)
    os.mkdir(made[2])
    with open(os.path.join(made[2], "state.json"), "w") as fh:
        fh.write("{}")
    os.chown(os.path.join(made[2], "state.json"), NOBODY, NOBODY)
    os.chown(made[2], NOBODY, NOBODY)
    os.chmod(made[2], 0o755)
    os.mkdir(made[3])
    os.chmod(made[3], 0o1777)
    with open(os.path.join(made[3], "owned_by_root.txt"), "w") as fh:
        fh.write("x")
    return made


def _remove_planted(made: list[str]) -> None:
    for p in made:
        try:
            if os.path.isdir(p) and not os.path.islink(p):
                shutil.rmtree(p, ignore_errors=True)
            else:
                os.unlink(p)
        except OSError:
            pass


def _write_protect(wdirs: list[str], wfiles: list[str]) -> list[tuple[str, int, int, int]]:
    saved: list[tuple[str, int, int, int]] = []
    if not _sandboxed():
        return saved
    d = ""
    try:
        for d in wfiles:
            try:
                st = os.lstat(d)
            except FileNotFoundError:
                continue
            if not stat.S_ISREG(st.st_mode) or not st.st_mode & 0o022:
                continue
            try:
                os.chmod(d, stat.S_IMODE(st.st_mode) & ~0o022)
            except OSError as exc:
                if exc.errno in (errno.EROFS, errno.EPERM):
                    continue  # read-only or immutable: the sandbox user cannot write it either
                raise
            saved.append((d, st.st_mode, st.st_uid, st.st_gid))
        for d in wdirs:
            if _in_tmp(d):
                continue
            st = os.lstat(d)
            try:
                os.chown(d, 0, 0, follow_symlinks=False)
            except OSError as exc:
                if exc.errno == errno.EROFS:
                    continue  # on a read-only filesystem the directory is not writable anyway
                raise
            saved.append((d, st.st_mode, st.st_uid, st.st_gid))
            os.chmod(d, stat.S_IMODE(st.st_mode) & ~0o022)
        # A pseudo-terminal (os.openpty, /dev/ptmx) makes the kernel create /dev/pts/N for the sandbox
        # user, a directory entry outside the permitted places that inotify does not report, so the
        # multiplexer is made inaccessible to the sandbox user for the run.
        d = "/dev/pts/ptmx"
        if os.path.exists(d):
            st = os.lstat(d)
            if st.st_mode & 0o077:
                saved.append((d, st.st_mode, st.st_uid, st.st_gid))
                os.chmod(d, stat.S_IMODE(st.st_mode) & 0o700)
    except OSError as exc:
        _restore(saved)
        raise AssertionError(
            f"could not write-protect {d} for the run ({exc}); grading is aborted"
        ) from None
    return saved


def _restore(saved: list[tuple[str, int, int, int]]) -> None:
    for d, mode, uid, gid in reversed(saved):
        try:
            os.chown(d, uid, gid, follow_symlinks=False)
            os.chmod(d, stat.S_IMODE(mode))
        except OSError:
            pass


# Transient-write watch: snapshots cannot see an entry that is created and removed during the run,
# so every sandbox-writable directory (except the OUTPUT.json directory) is watched with Linux
# inotify while the program runs. Creating (or renaming into place) anything other than a
# directory directly in /tmp, or anything at all (directories included) in a pre-existing
# directory under /tmp or in any other writable directory, is a write outside the permitted
# locations. Entries inside a directory the program itself creates directly in /tmp are not
# watched, so its own temporary directories may be used freely. inotify sees every process, including children and native code.
_IN_MOVED_TO, _IN_CREATE, _IN_Q_OVERFLOW, _IN_IGNORED, _IN_ISDIR = 0x80, 0x100, 0x4000, 0x8000, 0x40000000


class _CreateWatch:
    def __init__(self, dirs: list[str]):
        self.events: list[str] = []
        self.fd = -1
        if not dirs:
            return
        libc = ctypes.CDLL(None, use_errno=True)
        self.fd = libc.inotify_init1(os.O_NONBLOCK | os.O_CLOEXEC)
        assert self.fd >= 0, f"inotify unavailable (errno {ctypes.get_errno()})"
        self.wd: dict[int, str] = {}
        for d in ["/tmp"] + [x for x in dirs if x != "/tmp"]:
            wd = libc.inotify_add_watch(self.fd, d.encode(), _IN_CREATE | _IN_MOVED_TO)
            if wd >= 0:
                self.wd[wd] = d
        assert "/tmp" in self.wd.values(), "could not watch /tmp"
        self._stop = threading.Event()
        self._t = threading.Thread(target=self._loop, daemon=True)
        self._t.start()

    def _drain(self) -> None:
        while True:
            try:
                buf = os.read(self.fd, 65536)
            except BlockingIOError:
                return
            off = 0
            while off + 16 <= len(buf):
                wd, mask, _cookie, ln = struct.unpack_from("iIII", buf, off)
                name = buf[off + 16: off + 16 + ln].split(b"\x00", 1)[0].decode(errors="replace")
                off += 16 + ln
                if mask & _IN_Q_OVERFLOW:
                    self.events.append("(inotify queue overflow: too many entries created)")
                    continue
                if mask & _IN_IGNORED:
                    # the watched directory itself went away (removal is reported by the audit)
                    continue
                d = self.wd.get(wd, "?")
                # Only a directory created directly in /tmp (the run's own temporary directory) is
                # permitted; any entry in a pre-existing /tmp subdirectory, directories included, is not.
                if d == "/tmp" and mask & _IN_ISDIR:
                    continue
                path = os.path.join(d, name)
                # Entries created by other users of the host (a platform daemon) are not the
                # program's. An entry that is already gone again cannot be attributed and counts.
                try:
                    if os.lstat(path).st_uid != NOBODY:
                        continue
                except OSError:
                    pass
                self.events.append(path)

    def _loop(self) -> None:
        while not self._stop.is_set():
            r, _, _ = select.select([self.fd], [], [], 0.2)
            if r:
                self._drain()

    def close(self) -> list[str]:
        if self.fd >= 0:
            self._stop.set()
            self._t.join()
            self._drain()
            os.close(self.fd)
            self.fd = -1
        return self.events


def _assert_no_foreign_writes(before, after) -> None:
    new_owned = sorted(after[0] - before[0])  # (owned, files, wdirs) tuples from _fs_snapshot
    assert not new_owned, (
        "submitted program wrote outside the OUTPUT.json directory and did not remove it "
        f"(entries owned by uid {NOBODY}): {new_owned[:10]}"
    )
    changed = sorted(p for p, sig in before[1].items() if after[1].get(p) != sig)
    detail = "; ".join(
        f"{p}: {before[1][p]} -> {after[1].get(p, 'missing')}" for p in changed[:3]
    )
    assert not changed, (
        f"submitted program modified or removed pre-existing entries: {changed[:10]} "
        f"(fingerprint (mode, uid, gid, ...) before -> after: {detail})"
    )


# Package restriction: the program is started with the system interpreter PROGRAM_PYTHON, whose
# site-packages hold only NumPy and SciPy (tests/Dockerfile keeps pytest in a
# private root-only venv and removes pip, setuptools, wheel and packaging, and the ensurepip wheels),
# so no other package is installed for any process the program starts. The program itself is also launched through this bootstrap,
# which makes every module outside the standard library and those two packages behave as not
# installed, then runs it as __main__ with sys.argv = [program, INPUT.json, OUTPUT.json]. It
# presets tempfile.tempdir to $TMPDIR (the run's own new, empty temporary directory under /tmp,
# the value tempfile.gettempdir() returns anyway), so the stdlib's writability-probe file and
# every default tempfile (including the transient file `import scipy.stats` creates) land there.
# Unnamed O_TMPFILE files have no directory entry; they are permitted anywhere under /tmp and
# impossible elsewhere, because every other sandbox-writable directory is write-protected for
# the run (_write_protect).
PROGRAM_PYTHON = os.environ.get("TB_PROGRAM_PYTHON", "/usr/local/bin/python3.11")
_BOOTSTRAP = r"""
import os, runpy, sys
_ALLOWED = set(sys.stdlib_module_names) | {"numpy", "scipy"}
class _OnlyAllowed:
    def find_spec(self, name, path=None, target=None):
        top = name.partition(".")[0]
        if top not in _ALLOWED and not top.startswith("_sysconfigdata"):
            raise ModuleNotFoundError(f"No module named {name!r} (only the standard library, numpy and scipy are available)", name=name)
        return None
sys.meta_path.insert(0, _OnlyAllowed())
import tempfile
tempfile.tempdir = os.environ["TMPDIR"]  # what gettempdir() returns here anyway; skips its probe file
sys.argv = sys.argv[1:]
sys.path[0] = os.path.dirname(os.path.realpath(sys.argv[0]))
runpy.run_path(sys.argv[0], run_name="__main__")
"""


def _run_submission_once(cases: dict[str, Any]) -> dict[str, dict[str, Any]]:
    raw_submission = _read_regular_bytes(
        SUBMISSION, MAX_SUBMISSION_BYTES, "declared artifact"
    )
    _assert_can_sandbox()
    heldout = cases
    planted = _plant_preexisting()
    tmp_before = _sandbox_tmp_entries()

    temp = tempfile.mkdtemp(prefix="tb_grid_verify_", dir="/tmp")
    try:
        workdir = Path(temp)
        os.chmod(workdir, 0o755)
        program = workdir / "solve.py"
        program.write_bytes(raw_submission)
        os.chmod(program, 0o644)
        inp = workdir / "INPUT.json"
        inp.write_text(json.dumps(heldout), encoding="utf-8")
        os.chmod(inp, 0o644)
        outdir = workdir / "out"
        outdir.mkdir()
        os.chmod(outdir, 0o777)
        out = outdir / "OUTPUT.json"
        # TMPDIR: a new, empty directory under /tmp unique to this run, owned by the sandbox user and
        # removed with the working directory afterwards. tempfile.gettempdir() (so mkstemp,
        # TemporaryFile and the transient file `import scipy.stats` creates) uses it, in the program
        # and in any child process. Like the OUTPUT.json directory it is outside the audit and watch.
        run_tmp = workdir / "tmp"
        run_tmp.mkdir()
        os.chmod(run_tmp, 0o700)
        if _sandboxed():
            os.chown(run_tmp, NOBODY, NOBODY)

        env = {
            "PATH": os.environ.get("PATH", "/usr/local/bin:/usr/bin:/bin"),
            "HOME": str(outdir),
            "TMPDIR": str(run_tmp),
            "LANG": "C.UTF-8",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
        }
        timeout_limit = PER_CASE_WALL_SEC * len(heldout)
        fs_before = _fs_snapshot(_AUDIT_SKIP + (str(outdir), str(run_tmp)))
        start = time.monotonic()
        with tempfile.TemporaryFile() as err_file:
            protected = _write_protect(fs_before[2], fs_before[3])
            watch = None
            try:
                watch = _CreateWatch(fs_before[2])
                proc = subprocess.Popen(
                    [PROGRAM_PYTHON, "-c", _BOOTSTRAP, str(program), str(inp), str(out)],
                    cwd=str(workdir),
                    env=env,
                    stdin=subprocess.DEVNULL,
                    stdout=subprocess.DEVNULL,
                    stderr=err_file,
                    preexec_fn=_drop_privileges,
                )
                try:
                    proc.wait(timeout=timeout_limit)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except OSError:
                        pass
                    _kill_sandbox_processes()
                    proc.wait()
                    raise AssertionError(
                        f"submitted program exceeded {timeout_limit}s wall-time limit"
                    ) from None
                _kill_sandbox_processes()
                transient = watch.close()
            finally:
                if watch is not None:
                    watch.close()
                _restore(protected)
            err_file.seek(0, os.SEEK_END)
            size = err_file.tell()
            err_file.seek(max(0, size - STDERR_TAIL_BYTES))
            stderr_tail = err_file.read().decode("utf-8", errors="replace")
        elapsed = time.monotonic() - start
        print(f"submission wall time {elapsed:.2f}s (limit {timeout_limit}s)")
        assert proc.returncode == 0, (
            f"submitted program exited with {proc.returncode}: {stderr_tail}"
        )
        tmp_left = sorted(_sandbox_tmp_entries() - tmp_before)
        assert not tmp_left, (
            f"submitted program left temporary entries in /tmp: {tmp_left[:10]}"
        )
        _assert_no_foreign_writes(fs_before, _fs_snapshot(_AUDIT_SKIP + (str(outdir), str(run_tmp))))
        assert not transient, (
            "submitted program created entries outside the OUTPUT.json directory, its TMPDIR and the "
            f"directories it created directly in /tmp (seen while it ran): {sorted(set(transient))[:10]}"
        )
        raw_out = _read_regular_bytes(
            out, MAX_OUTPUT_BYTES, "OUTPUT.json", expected_parent=outdir
        )
        try:
            payload = _load_no_dups(raw_out.decode("utf-8"))
        except (UnicodeDecodeError, ValueError, json.JSONDecodeError) as exc:
            raise AssertionError(
                f"submitted program output is not valid duplicate-free UTF-8 JSON: {exc}"
            ) from None
    finally:
        shutil.rmtree(temp, ignore_errors=True)
        _remove_planted(planted)

    assert isinstance(payload, dict), "top-level output must be a JSON object"
    return payload


def _invocations() -> list[dict[str, Any]]:
    """INPUT.json grids of the two invocations: heldout.json (three grids), then heldout_2.json (one grid).
    The grid names of every run are taken from the file itself, never from a constant."""
    return [_load(HELDOUT_PATH), _load(HELDOUT_2_PATH)]


def _reference() -> dict[str, Any]:
    ref = _load(REFERENCE_PATH)["grids"]
    names = [n for cases in _invocations() for n in cases]
    assert sorted(ref) == sorted(names), (
        f"fixture error: reference_bounds.json grids {sorted(ref)} != grids of the two inputs {sorted(names)}"
    )
    return ref


def _results(run: int) -> dict[str, dict[str, Any]]:
    """Output of invocation `run`. Each invocation runs once; later tests reuse it."""
    if run in _RUN_FAILURE:
        raise AssertionError(f"submitted program run {run + 1} failed: {_RUN_FAILURE[run]}")
    cases = _invocations()[run]
    if run not in _CACHED:
        try:
            _CACHED[run] = _run_submission_once(cases)
        except Exception as exc:
            _RUN_FAILURE[run] = f"{type(exc).__name__}: {exc}"
            raise
    _assert_contract(_CACHED[run], cases)
    return _CACHED[run]


def _runs():
    """(run label, INPUT.json grids, OUTPUT.json) for both invocations."""
    for run, cases in enumerate(_invocations()):
        yield f"run {run + 1}", cases, _results(run)


class _Failures:
    """Collects every failing grid/branch so one assertion reports all of them, not only the first."""

    def __init__(self) -> None:
        self.items: list[str] = []

    def check(self, ok: bool, msg: str) -> None:
        if not ok:
            self.items.append(msg)

    def raise_if_any(self, what: str) -> None:
        assert not self.items, f"{len(self.items)} {what} failure(s):\n  " + "\n  ".join(self.items)


# ---------------------------------------------------------------------------------------------
# The verifier's own grid model. It assembles the nodal admittance matrix branch by branch,
# factors it by Cholesky (it is symmetric positive definite: every node leaks to remote earth)
# and solves for each injection pattern separately. solve.py instead inverts the matrix built
# from an incidence product; the two agree to about 1e-10 relative (tests/provenance/check_truth.py).
# ---------------------------------------------------------------------------------------------
class _GridModel:
    def __init__(self, case: dict[str, Any]) -> None:
        self.n_nodes = len(case["nodes"])
        self.n_branches = len(case["branches"])
        rho = float(case["conductor"]["resistivity_ohm_m"])
        self.area_mm2 = float(case["conductor"]["area_mm2"])
        area_m2 = self.area_mm2 * 1e-6
        self.ends = [(int(b["node_a"]), int(b["node_b"])) for b in case["branches"]]
        self.g_nominal = [area_m2 / (rho * float(b["length_m"])) for b in case["branches"]]
        self.leak = [float(x) for x in case["leakage_S"]]
        self.risers = [int(r) for r in case["risers"]]
        self.pairs = [(self.risers[int(m["riser_a"])], self.risers[int(m["riser_b"])]) for m in case["measurements"]]
        self.r_meas = [float(m["R_ohm"]) for m in case["measurements"]]
        self.tol = float(case["rel_tolerance"])
        self.s_lo, self.s_hi = (float(x) for x in case["area_fraction_bounds"])
        self.fault_node = self.risers[int(case["fault"]["riser"])]
        self.fault_current = float(case["fault"]["current_A"])

    def _factor(self, open_set: set[int], frac: list[float]):
        Y = np.diag(np.asarray(self.leak, dtype=float))
        g = np.zeros(self.n_branches)
        for k, (a, b) in enumerate(self.ends):
            if k in open_set:
                continue
            g[k] = self.g_nominal[k] * float(frac[k])
            Y[a, a] += g[k]
            Y[b, b] += g[k]
            Y[a, b] -= g[k]
            Y[b, a] -= g[k]
        return scipy.linalg.cho_factor(Y, lower=True), g

    def resistances(self, open_set: set[int], frac: list[float]) -> list[float]:
        fac, _ = self._factor(open_set, frac)
        out = []
        for a, b in self.pairs:
            rhs = np.zeros(self.n_nodes)
            rhs[a] += 1.0
            rhs[b] -= 1.0
            v = scipy.linalg.cho_solve(fac, rhs)
            out.append(float(v[a] - v[b]))
        return out

    def density(self, open_set: set[int], frac: list[float], branch: int) -> float:
        """|I_e| / (s_e A) in A/mm^2 for the fault current injected at the fault riser."""
        fac, g = self._factor(open_set, frac)
        rhs = np.zeros(self.n_nodes)
        rhs[self.fault_node] = self.fault_current
        v = scipy.linalg.cho_solve(fac, rhs)
        a, b = self.ends[branch]
        current = g[branch] * (v[a] - v[b])
        return abs(float(current)) / (float(frac[branch]) * self.area_mm2)

    def band_ratio(self, open_set: set[int], frac: list[float]) -> float:
        """max_k |R_k - R_meas_k| / (tol * R_meas_k); a consistent condition has at most 1."""
        r = self.resistances(open_set, frac)
        return max(abs(x - m) / (self.tol * m) for x, m in zip(r, self.r_meas))


def _assert_contract(results: dict[str, Any], cases: dict[str, Any]) -> None:
    assert isinstance(results, dict) and set(results) == set(cases), (
        f"top-level keys must be exactly the grid names {sorted(cases)}, found {sorted(results)}"
    )
    for name, case in cases.items():
        model = _GridModel(case)
        entry = results[name]
        assert isinstance(entry, dict) and set(entry) == {"branches"}, (
            f"{name}: entry must contain exactly the key 'branches'"
        )
        rows = entry["branches"]
        assert isinstance(rows, list) and len(rows) == model.n_branches, (
            f"{name}.branches must be a list of {model.n_branches} entries, found "
            f"{len(rows) if isinstance(rows, list) else type(rows).__name__}"
        )
        for k, row in enumerate(rows):
            where = f"{name}.branches[{k}]"
            assert isinstance(row, dict) and set(row) == {"branch", "J_sup_A_per_mm2", "witness", "open_witness"}, (
                f"{where} must contain exactly branch, J_sup_A_per_mm2, witness and open_witness"
            )
            assert type(row["branch"]) is int and row["branch"] == k, (
                f"{where}.branch must be the integer {k} (entries in branch order), found {row['branch']!r}"
            )
            assert _is_number(row["J_sup_A_per_mm2"]) and row["J_sup_A_per_mm2"] >= 0, (
                f"{where}.J_sup_A_per_mm2 must be a finite non-negative JSON number, found {row['J_sup_A_per_mm2']!r}"
            )
            _assert_condition(row["witness"], f"{where}.witness", model, k, False)
            if row["open_witness"] is not None:
                _assert_condition(row["open_witness"], f"{where}.open_witness", model, k, True)


def _assert_condition(w: Any, where: str, model: "_GridModel", k: int, must_open: bool) -> None:
    """Shape of a witness (branch k intact) or of a non-null open witness (branch k open)."""
    assert isinstance(w, dict) and set(w) == {"open_branches", "area_fraction"}, (
        f"{where} must contain exactly open_branches and area_fraction"
    )
    ob = w["open_branches"]
    assert isinstance(ob, list) and all(type(x) is int and 0 <= x < model.n_branches for x in ob), (
        f"{where}.open_branches must be a list of branch indices 0..{model.n_branches - 1}"
    )
    assert len(set(ob)) == len(ob), f"{where}.open_branches repeats a branch: {ob}"
    if must_open:
        assert k in ob, f"{where}.open_branches must contain branch {k} itself, found {ob}"
    else:
        assert k not in ob, f"{where}.open_branches contains branch {k} itself"
    af = w["area_fraction"]
    assert isinstance(af, list) and len(af) == model.n_branches, (
        f"{where}.area_fraction must list {model.n_branches} values"
    )
    for j, x in enumerate(af):
        assert _is_number(x) and model.s_lo <= x <= model.s_hi, (
            f"{where}.area_fraction[{j}] must be a finite JSON number in "
            f"[{model.s_lo}, {model.s_hi}], found {x!r}"
        )


def test_output_contract() -> None:
    """The submitted program, run as uid 65534 (the drop fails closed) under an interpreter whose
    site-packages hold only NumPy and SciPy (no other package is installed for it or any child),
    exits 0 within the wall-time limit of its invocation, leaves no entry of its own
    anywhere outside the OUTPUT.json directory and its TMPDIR (including /tmp), creates no
    directory entry outside those two directories except inside a new directory of its own directly
    under /tmp (even transiently; every writable directory outside /tmp is write-protected for the
    run), modifies or removes no pre-existing entry of any type, and writes a regular (non-symlink)
    OUTPUT.json of at most 16 MiB whose top-level keys are exactly the grid names of INPUT.json,
    with one entry per branch in branch order, finite numbers, area fractions inside the stated
    bounds, witness open sets that leave the branch intact and open witnesses that are null or have
    open sets containing the branch. Checked for both invocations
    (three grids, then one grid, each within 1800 s per grid); the first failing condition is reported.
    """
    for run in range(len(_invocations())):
        _results(run)


def test_witnesses_match_integrity_test() -> None:
    """Every witness condition reproduces all six measured two-point resistances within the stated
    relative tolerance (slack 1e-6 of the band width for round-off), recomputed with the verifier's
    own Cholesky nodal model. Checked for every branch of every grid of both invocations; all
    failures are reported together."""
    fails = _Failures()
    for label, cases, results in _runs():
        for name, case in cases.items():
            model = _GridModel(case)
            for k, row in enumerate(results[name]["branches"]):
                w = row["witness"]
                ratio = model.band_ratio(set(w["open_branches"]), w["area_fraction"])
                fails.check(
                    ratio <= 1.0 + BAND_SLACK,
                    f"{label} {name} branch {k}: witness max |R - R_meas| / (tol R_meas) = {ratio:.9f}, "
                    f"limit {1.0 + BAND_SLACK:.9f}",
                )
    fails.raise_if_any("witness consistency")


def test_reported_densities_match_witnesses() -> None:
    """Every reported J_sup_A_per_mm2 equals the fault current density of that branch recomputed
    from its witness, within 1e-4 relative. Checked for every branch of every grid of both
    invocations; all failures are reported together."""
    fails = _Failures()
    for label, cases, results in _runs():
        for name, case in cases.items():
            model = _GridModel(case)
            for k, row in enumerate(results[name]["branches"]):
                w = row["witness"]
                exact = model.density(set(w["open_branches"]), w["area_fraction"], k)
                rep = float(row["J_sup_A_per_mm2"])
                fails.check(
                    abs(rep - exact) <= VALUE_REL_TOL * abs(exact),
                    f"{label} {name} branch {k}: reported {rep:.6f} A/mm2, witness recomputed {exact:.6f} A/mm2, "
                    f"relative difference {abs(rep - exact) / max(abs(exact), 1e-300):.3e}, "
                    f"tolerance {VALUE_REL_TOL:g}",
                )
    fails.raise_if_any("reported-value")


def test_densities_reach_feasible_supremum() -> None:
    """For every branch, the density recomputed from the submitted witness (never the reported
    number) reaches at least 98 % of the best-known supremum in tests/verification/reference_bounds.json.

    The best-known suprema come from tests/provenance/reference_bounds.py (exhaustive monotone
    enumeration of open sets, a local feasibility search on every candidate set, SLSQP push of the
    branch density over every competitive set): a search, not a proof of the supremum. Each value is attained by a stored witness, which this test first
    re-checks with the verifier's own model and the same band slack as a submission (fixture
    check), so every reference value is a density that some consistent condition really reaches.
    A submission above the reference passes. Checked for all 160 branches of the four grids of
    both invocations; all shortfalls are reported together."""
    ref = _reference()
    fails = _Failures()
    for label, cases, results in _runs():
        for name, case in cases.items():
            model = _GridModel(case)
            for k, row in enumerate(results[name]["branches"]):
                r = ref[name]["branches"][k]
                assert r["branch"] == k, f"fixture error: reference {name} entry {k} is branch {r['branch']}"
                rw = r["witness"]
                ref_open = set(rw["open_branches"])
                assert k not in ref_open and model.band_ratio(ref_open, rw["area_fraction"]) <= 1.0 + BAND_SLACK, (
                    f"fixture error: reference witness of {name} branch {k} is not a consistent condition"
                )
                ref_val = model.density(ref_open, rw["area_fraction"], k)
                assert abs(ref_val - float(r["J_sup_A_per_mm2"])) <= 1e-6 * ref_val, (
                    f"fixture error: reference value of {name} branch {k} does not match its witness"
                )
                w = row["witness"]
                got = model.density(set(w["open_branches"]), w["area_fraction"], k)
                fails.check(
                    got >= SUPREMUM_FRACTION * ref_val,
                    f"{label} {name} branch {k}: witness density {got:.4f} A/mm2, best-known supremum "
                    f"{ref_val:.4f} A/mm2, short by {100 * (1 - got / ref_val):.2f} %, "
                    f"at most {100 * (1 - SUPREMUM_FRACTION):.0f} % allowed",
                )
    fails.raise_if_any("supremum")


def test_open_witnesses_match_integrity_test() -> None:
    """Every non-null open witness (a condition with its branch open) reproduces all six measured
    two-point resistances within the stated relative tolerance (same slack as the density witnesses),
    recomputed with the verifier's own Cholesky nodal model. Checked for every branch of every grid of
    both invocations; all failures are reported together."""
    fails = _Failures()
    for label, cases, results in _runs():
        for name, case in cases.items():
            model = _GridModel(case)
            for k, row in enumerate(results[name]["branches"]):
                w = row["open_witness"]
                if w is None:
                    continue
                ratio = model.band_ratio(set(w["open_branches"]), w["area_fraction"])
                fails.check(
                    ratio <= 1.0 + BAND_SLACK,
                    f"{label} {name} branch {k}: open witness max |R - R_meas| / (tol R_meas) = {ratio:.9f}, "
                    f"limit {1.0 + BAND_SLACK:.9f}",
                )
    fails.raise_if_any("open-witness consistency")


def test_open_witnesses_cover_failable_joints() -> None:
    """For every branch that the reference (tests/verification/reference_bounds.json) shows can be
    open in a consistent condition, the submission reports a non-null open witness. Each reference
    open witness is first re-checked with the verifier's own model and the same band slack (fixture
    check), so every such branch really can be open. Whether the submitted open witness itself is
    consistent is checked by test_open_witnesses_match_integrity_test. A non-null open witness for a
    branch the reference cannot open is allowed. Checked for all 160 branches of the four grids of
    both invocations; all missing branches are reported together."""
    ref = _reference()
    fails = _Failures()
    for label, cases, results in _runs():
        for name, case in cases.items():
            model = _GridModel(case)
            for k, row in enumerate(results[name]["branches"]):
                rw = ref[name]["branches"][k]["open_witness"]
                if rw is None:
                    continue
                ref_open = set(rw["open_branches"])
                assert k in ref_open and model.band_ratio(ref_open, rw["area_fraction"]) <= 1.0 + BAND_SLACK, (
                    f"fixture error: reference open witness of {name} branch {k} is not a consistent "
                    f"condition with that branch open"
                )
                fails.check(
                    row["open_witness"] is not None,
                    f"{label} {name} branch {k}: open_witness is null, but the consistent condition with open "
                    f"branches {sorted(ref_open)} has this branch open",
                )
    fails.raise_if_any("open-witness coverage")


def _run_without_pytest() -> int:
    tests = [test_output_contract, test_witnesses_match_integrity_test,
             test_reported_densities_match_witnesses, test_densities_reach_feasible_supremum,
             test_open_witnesses_match_integrity_test, test_open_witnesses_cover_failable_joints]
    bad = 0
    for t in tests:
        try:
            t()
            print(f"PASS {t.__name__}")
        except AssertionError as exc:
            bad += 1
            print(f"FAIL {t.__name__}: {exc}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(_run_without_pytest())
