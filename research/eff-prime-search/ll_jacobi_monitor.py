"""Read committed M344700023 PrMers LL checkpoints and verify their Jacobi symbols."""
import argparse
import contextlib
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import select
import shutil
import stat
import struct
import subprocess
import sys
import tempfile
import time

import ll_jacobi
import prmers_handoff as h


ROOT = Path.home() / "Library/Application Support/eff-prime-search"
HANDOFF = ROOT / "prmers-handoff"
STATE = ROOT / "ll-jacobi-monitor"


def qualification(run):
    seed = h.read_json(run / "seed.json")
    match = h.read_json(run / "matched.json")
    if seed is None or match is None:
        return None
    if (not isinstance(seed, dict) or not isinstance(match, dict) or seed.get("exponent") != h.P
            or match.get("exponent") != h.P or match.get("full_bytes_matched") != h.WIDTH
            or type(seed.get("step")) is not int or type(match.get("gpu_step")) is not int
            or not 0 <= seed["step"] < match["gpu_step"] <= h.P - 2
            or not re.fullmatch("[0-9a-f]{64}", str(match.get("canonical_sha256", "")))
            or (run / "worktodo.txt").exists()):
        raise ValueError("unexpected production seed, assignment or independent CPU comparison")
    return match


def identity(fd):
    s = os.fstat(fd)
    if not stat.S_ISREG(s.st_mode):
        raise ValueError("checkpoint is not a regular file")
    return f"{s.st_dev:x}-{s.st_ino:x}-{s.st_size:x}-{s.st_mtime_ns:x}"


def classify(p, step, value, checks):
    if any(c["status"] == "verified_factor" for c in checks):
        return "verified_factor"
    modulus = (ll_jacobi.g.mpz(1) << p) - 1
    if value in (2, modulus - 1):
        return "fixed_point"
    if value == modulus - 2 or (value == 0 and step < p - 2):
        return "leads_to_fixed_point"
    if any(c["status"] != "passed" for c in checks):
        return "inconsistent_residue"
    return "passed"


def keep_passing(state, last, label, **details):
    manifest = state / (label + ".json")
    if last and not manifest.exists():
        source = state / last["canonical_file"]
        if source.is_file():
            saved = state / f"{label}-{last['canonical_sha256']}.bin"
            if not saved.exists():
                os.link(source, saved)
            h.write_json(manifest, dict(last, canonical_file=saved.name, **details))


def inspect(fd, match, state, decoder):
    key = identity(fd)
    receipt = state / "checks" / (key + ".json")
    if receipt.exists():
        return
    pinned = Path("/dev/fd") / str(fd)
    report = {"exponent": h.P, "native_identity": key}
    step = None
    try:
        os.lseek(fd, 0, os.SEEK_SET)
        step = h.native_step(pinned, validate=True)
        if step < match["gpu_step"]:
            return
        report["step"] = step
        with tempfile.TemporaryDirectory(prefix="decode-", dir=state) as td:
            scratch = Path(td)
            os.lseek(fd, 0, os.SEEK_SET)
            proc = subprocess.run([decoder, "extract", str(h.P), pinned, scratch], pass_fds=(fd,),
                                  text=True, capture_output=True)
            if proc.returncode:
                raise ValueError("stock decoder failed: " + proc.stderr.strip()[-800:])
            canonical = scratch / f"expected-{step}.bin"
            raw = canonical.read_bytes()
            if len(raw) != h.WIDTH or identity(fd) != key:
                raise ValueError("decoded width or native file identity changed")
            os.close(fd)  # Only the 43 MB canonical residue is needed for the expensive symbols.
            sha = hashlib.sha256(raw).hexdigest()
            report.update(canonical_sha256=sha, canonical_low64=raw[-8:].hex())
            if step == match["gpu_step"] and sha != match["canonical_sha256"]:
                raise ValueError("decoded CPU comparison checkpoint has a different digest")
            previous = h.read_json(state / f"step-{step}.json")
            if previous and previous.get("canonical_sha256") == sha:
                report.update(status="duplicate", original=previous["native_identity"])
            else:
                value = ll_jacobi.g.mpz.from_bytes(raw, "big")
                del raw
                report["canonical_zero"] = (value == 0)
                checks = list(ll_jacobi.check_symbols(h.P, step, value))
                report.update(status=classify(h.P, step, value, checks), symbols=checks)
                if previous and previous.get("canonical_sha256") != sha:
                    report["conflicting_checkpoint"] = previous.get("canonical_sha256")
                if report["status"] == "passed" and "conflicting_checkpoint" not in report:
                    last = h.read_json(state / "last-good.json") or {}
                    if step > last.get("step", -1):
                        if step == h.P - 2:
                            keep_passing(state, last, "before-final")
                        name = f"good-{step}-{sha}.bin"
                        with canonical.open("rb") as completed:
                            os.fsync(completed.fileno())
                        os.replace(canonical, state / name)
                        h.write_json(state / "last-good.json", dict(report, canonical_file=name))
                        for old in state.glob("good-*.bin"):
                            if old.name != name:
                                old.unlink()
    except (ValueError, struct.error) as exc:
        report.update(status="invalid_checkpoint", detail=str(exc))
    report["checked_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    if step is not None and report["status"] not in ("duplicate", "invalid_checkpoint"):
        index = state / f"step-{step}.json"
        if not index.exists():
            h.write_json(index, report)
    if report["status"] not in ("passed", "duplicate") or "conflicting_checkpoint" in report:
        # Later LL states can regain the expected signs after an error. Keep the
        # passing residue available when the first alert arrived as well.
        keep_passing(state, h.read_json(state / "last-good.json"), "before-first-alert",
                     alert_step=step, alert_status=report["status"])
        h.write_json(state / "alert.json", report)
    h.write_json(receipt, report)
    print(json.dumps(report), flush=True)


def readable(path):
    return os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)


def collect(run, match, state, held):
    # Stock publishes by renaming .new to the current name. Pin the two immutable
    # committed inodes so rotation or terminal cleanup cannot change a decoder's input.
    for name in (h.NAME, h.NAME + ".old"):
        try:
            fd = readable(run / name)
        except FileNotFoundError:
            continue
        try:
            key = identity(fd)
            if key in held or (state / "checks" / (key + ".json")).exists():
                continue
            try:
                step = h.native_step(Path("/dev/fd") / str(fd))
            except (ValueError, OSError, struct.error):
                step = -1  # inspect records the precise validation error.
            if 0 <= step < match["gpu_step"]:
                continue
            held[key] = (step, fd)
            fd = None
        finally:
            if fd is not None:
                os.close(fd)


def pin_terminal(run, state, held, fd):
    # The released client briefly publishes and then unlinks its final save.
    # A directory event can be coalesced with cleanup. Keep the writing inode
    # until its rename or removal, and accept an unlinked one only with a
    # CRC-validated native terminal result and a complete readable save.
    path = run / (h.NAME + ".new")
    if fd is None:
        try:
            fd = readable(path)
        except FileNotFoundError:
            return None
    info = os.fstat(fd)
    header = os.pread(fd, 20, 0)
    if len(header) == 20 and struct.unpack("<5I", header) != (2, h.P, 2, 1, h.P - 2):
        os.close(fd)
        return None
    try:
        writing = path.stat().st_ino == info.st_ino
    except FileNotFoundError:
        writing = False
    if writing:
        if time.time() - info.st_mtime < 120:
            return fd
        os.close(fd)
        return None
    if len(header) == 20 and info.st_size == h.SIZE:
        key = identity(fd)
        if not info.st_nlink and not h.terminal_row(h.read_json(run / f"{h.P}_ll_result.json")):
            if time.time() - info.st_mtime < 120:
                return fd
        elif key not in held and not (state / "checks" / (key + ".json")).exists():
            held[key] = (h.P - 2, fd)
            return None
    os.close(fd)
    return None


def terminal_coverage(stage, state):
    record = h.read_json(stage / "terminal.json") or {}
    stock = record.get("stock_ll_result")
    if h.terminal_row(stock):
        final = h.read_json(state / f"step-{h.P-2}.json")
        good = h.read_json(state / "last-good.json") or {}
        coverage = {"exponent": h.P, "step": h.P-2, "last_good_step": good.get("step"),
                    "stock_res64": stock["res64"], "observation": final.get("status") if final else "unobserved"}
        if final and (final.get("canonical_low64") != stock["res64"].lower() or
                      final.get("canonical_zero") != (stock["status"] == "P")):
            coverage.update(observation="terminal_result_disagreement", status="terminal_result_disagreement",
                            canonical_low64=final.get("canonical_low64"), canonical_zero=final.get("canonical_zero"))
            keep_passing(state, h.read_json(state / "before-final.json"), "before-first-alert",
                         alert_step=h.P-2, alert_status=coverage["status"])
            h.write_json(state / "alert.json", coverage)
        if coverage != h.read_json(state / "terminal-coverage.json"):
            h.write_json(state / "terminal-coverage.json", coverage)
            print(json.dumps(coverage), flush=True)


def supervise(stage, state, once, decoder):
    run = stage / "production"
    match = qualification(run)
    if match is None:
        return 0
    state.mkdir(mode=0o700, exist_ok=True, parents=True)
    (state / "checks").mkdir(mode=0o700, exist_ok=True)
    with (state / "monitor.lock").open("a") as lock, contextlib.ExitStack() as stack:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 0
        for abandoned in state.glob("decode-*"):
            shutil.rmtree(abandoned)
        queue = stack.enter_context(contextlib.closing(select.kqueue()))
        directory = os.open(run, os.O_RDONLY)
        stack.callback(os.close, directory)
        queue.control([select.kevent(directory, filter=select.KQ_FILTER_VNODE, flags=select.KQ_EV_ADD | select.KQ_EV_CLEAR,
                                     fflags=select.KQ_NOTE_WRITE | select.KQ_NOTE_RENAME | select.KQ_NOTE_DELETE)], 0, 0)
        held = {}
        active = pending = None
        try:
            while True:
                if active and active[0].poll() is not None:
                    proc, key = active
                    held.pop(key)
                    active = None
                    if proc.returncode:
                        raise RuntimeError(f"observer child exited {proc.returncode}; will retry")
                collect(run, match, state, held)
                pending = pin_terminal(run, state, held, pending)
                # Rapid repeated client restarts can leave removed inodes pinned
                # behind a lengthy Jacobi computation. Release them on low space.
                if (held or pending is not None) and shutil.disk_usage(state).free < h.SIZE + 2*h.WIDTH:
                    print("Jacobi observation deferred to preserve native checkpoint space", flush=True)
                    return 0
                if not active and held:
                    key = min(held, key=lambda k: held[k][0])
                    fd = held[key][1]
                    args = [sys.executable, "-B", __file__, "--handoff", stage, "--state", state,
                            "--decoder", decoder, "--fd", str(fd)]
                    active = (subprocess.Popen(args, pass_fds=(fd, lock.fileno())), key)
                    os.close(fd)
                    held[key] = (held[key][0], None)
                if not active and pending is None and (once or (stage / "terminal.json").exists()):
                    terminal_coverage(stage, state)
                    return 0
                queue.control(None, 1, 1 if once or active or pending is not None else 30)
        finally:
            if active and active[0].poll() is None:
                active[0].terminate()
                active[0].wait()
            if pending is not None:
                os.close(pending)
            for _, fd in held.values():
                if fd is not None:
                    os.close(fd)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--handoff", type=Path, default=HANDOFF)
    parser.add_argument("--state", type=Path, default=STATE)
    parser.add_argument("--decoder", type=Path)
    parser.add_argument("--once", action="store_true")
    parser.add_argument("--fd", type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    decoder = args.decoder or args.handoff / "mlucas_export_marin"
    if args.fd is not None:
        match = qualification(args.handoff / "production")
        if match is None:
            raise ValueError("qualified assignment is missing")
        inspect(args.fd, match, args.state, decoder)
        return 0
    return supervise(args.handoff, args.state, args.once, decoder)


if __name__ == "__main__":
    raise SystemExit(main())
