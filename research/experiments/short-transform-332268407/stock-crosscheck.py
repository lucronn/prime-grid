"""Stop a released PrMers run at a specified full check and compare its complete output."""
import argparse
from contextlib import ExitStack
import errno
import fcntl
import json
import os
from pathlib import Path
import pty
import re
import select
import signal
import struct
import subprocess
import sys
import tempfile
import threading
import time

root = Path(__file__).resolve().parent
production = root.parent / "prp-332268407"
binary = root.parent / "prmers-ll/prmers"
sys.path.insert(0, str(production))
from prmers_handoff import RUNTIME, clone, digest, tool_module

handoff = tool_module(root / "accept-handoff.py")
idle_threshold = 600
stop = threading.Event()


def idle_seconds():
    raw = subprocess.check_output(["/usr/sbin/ioreg", "-r", "-d", "1", "-c", "IOHIDSystem"], timeout=3)
    samples = re.findall(rb'"HIDIdleTime"\s*=\s*(\d+)', raw)
    if not samples:
        raise RuntimeError("Mac idle time is unavailable")
    return min(map(int, samples)) / 1e9


def prepare_attempt(checkpoint, log, transfer):
    """Restore only an exact staged backup. Keep the previous attempt and trace together."""
    expected = transfer["staged_native_sha256"]
    backup = checkpoint.with_suffix(".ckpt.old")
    pending = checkpoint.with_suffix(".ckpt.new")
    changed = not checkpoint.exists() or digest(checkpoint) != expected
    if changed:
        if not backup.is_file() or digest(backup) != expected:
            raise ValueError("neither staged checkpoint nor backup matches the transfer")
        if checkpoint.exists():
            with checkpoint.open("rb") as src:
                *_, good = struct.unpack("<IIIIIdII", src.read(36))
            if good == transfer["staged_live_step"] + handoff.block:
                return False  # Validate the completed save, including the trace, without rerunning.
            anchor = transfer["last_native_verified"]
            step = handoff.checkpoint_step(checkpoint, handoff.p, anchor, handoff.native_bytes)
            if (good != anchor or step is None or not transfer["staged_live_step"] <= step < handoff.first_proof):
                raise ValueError("unexpected saved state; keeping it for inspection")
    if log.exists() and b"Check FAILED!" in log.read_bytes():
        raise ValueError("previous Gerbicz check failed; keeping the attempt for inspection")
    if changed or log.exists() or pending.exists():
        archive = Path(tempfile.mkdtemp(prefix="interrupted-", dir=checkpoint.parent))
        if changed:
            if checkpoint.exists():
                os.link(checkpoint, archive / checkpoint.name)
            restored = archive / "restore.ckpt"
            clone(backup, restored)
            if digest(restored) != expected:
                raise ValueError("restored staged backup differs from the transfer")
            os.replace(restored, checkpoint)
        for path in (log, pending):
            if path.exists():
                path.rename(archive / path.name)
    return True


def run_stock(stage, level, target, log, lock_fds, idle_only):
    policy = ('(version 1)(allow default)(deny network*)(deny file-write*)'
              '(allow file-write* (subpath ' + json.dumps(str(stage)) + ')(literal "/dev/null")(literal "/dev/tty"))')
    command = ["/usr/bin/nice", "-n", "16", "/usr/bin/sandbox-exec", "-p", policy, str(binary),
               "332268407", "-prp", "-engine-marin", "-glblock", "64", "-checklevel", str(level), "-proof", "7",
               "-d", "0", "-t", "14400", "-f", str(stage)]
    passed = f"Check passed! iter={target}".encode()
    if stop.is_set() or (idle_only and idle_seconds() < idle_threshold):
        return False
    with log.open("xb") as trace, (stage / "production.log").open("ab", buffering=0) as production_log:
        master, slave = pty.openpty()
        try:
            child = subprocess.Popen(command, cwd=stage, stdin=subprocess.DEVNULL, stdout=slave, stderr=slave,
                                     pass_fds=lock_fds, start_new_session=True)
        except BaseException:
            os.close(master)
            raise
        finally:
            os.close(slave)
        start = time.monotonic()
        next_idle_check = start
        sent = None
        recent = b""
        try:
            while True:
                if select.select([master], [], [], 0.1)[0]:
                    try:
                        part = os.read(master, 8192)
                    except OSError as e:
                        if e.errno != errno.EIO:
                            raise
                        part = b""
                    if not part:
                        break
                    trace.write(part)
                    trace.flush()
                    production_log.write(part)
                    recent = (recent + part)[-32768:]
                now = time.monotonic()
                if sent is None and idle_only and now >= next_idle_check:
                    if idle_seconds() < idle_threshold:
                        stop.set()
                    next_idle_check = now + 1
                if sent is None and (stop.is_set() or passed in recent or b"Check FAILED!" in recent or now - start > 110):
                    if child.poll() is None:
                        child.send_signal(signal.SIGINT)
                        sent = now
                if sent is not None and now - sent > 60:
                    raise TimeoutError("released client did not finish saving")
                if child.poll() is not None and not select.select([master], [], [], 0)[0]:
                    break
            child.wait(timeout=30)
        finally:
            os.close(master)
            if child.poll() is None:
                child.send_signal(signal.SIGINT)
                try:
                    child.wait(timeout=35)
                except subprocess.TimeoutExpired:
                    child.terminate()
                    child.wait(timeout=15)
    if stop.is_set() and passed not in recent and b"Check FAILED!" not in recent:
        return False
    if (child.returncode not in (0, 1) or passed not in recent or b"Check FAILED!" in recent
            or b"Resuming from a checkpoint." not in recent or b"Proof of power 7" not in recent
            or b"proof generation disabled" in recent or b"missing or damaged" in recent
            or b"Interrupted by user, state saved at iteration " not in recent):
        raise RuntimeError(f"unexpected termination, exit={child.returncode}; see {log}")
    return True


def crosscheck(staged, idle_only):
    stage = production if staged is None else root / f"release-after-short-{staged}"
    checkpoint = stage / handoff.name
    if idle_only:
        print("Waiting for 600 seconds without Mac input.", flush=True)
        while not stop.is_set() and idle_seconds() < idle_threshold:
            stop.wait(10)
    if stop.is_set():
        return 75
    with ExitStack() as locks:
        lock_fds = []
        for directory in dict.fromkeys((production, stage)):
            lock = locks.enter_context((directory / "worker.lock").open("a+"))
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            lock_fds.append(lock.fileno())
        if any(digest(binary.parent / path) != expected for path, expected in RUNTIME.items()):
            raise ValueError("unexpected released binary or dependency")
        if (stage / "worktodo.txt").exists():
            raise ValueError("unexpected extra assignment")
        if staged is None:
            target, level = 4279, 2
            log = root / "released-client.log"
            if digest(checkpoint) != "0e5c52b007aec040786f2dfbe9d7ef5c19e1aaeb3dfdc4a2aef389e4b62dcaf5":
                raise ValueError("production checkpoint has already advanced or changed")
            launch = True
        else:
            transfer = handoff.read_transfer(stage, staged)
            target = staged + handoff.block
            level = (target - transfer["last_native_verified"]) // handoff.block
            log = root / f"released-after-short-{target}.log"
            if handoff.comparison_source(transfer) is None:
                for prefix in ("", "product-"):
                    if (root / f"segment-{prefix}{target}.bin").stat().st_size != handoff.width:
                        raise ValueError("missing independently computed comparison")
            launch = prepare_attempt(checkpoint, log, transfer)
            if launch and digest(production / handoff.name) != transfer["previous_native_sha256"]:
                raise ValueError("production checkpoint differs from the transfer anchor")
        if launch and not run_stock(stage, level, target, log, tuple(lock_fds), idle_only):
            print("Stopped before the check completed. Retry with the same arguments.", flush=True)
            return 75
        if staged is not None:
            live = handoff.checked_live(checkpoint, log.read_text(), transfer, target)
            handoff.compare_registers(checkpoint, target, transfer, root)
        else:
            with checkpoint.open("rb") as inp:
                ver, exp, mode, back, live, elapsed, block, good = struct.unpack("<IIIIIdII", inp.read(36))
            if ((ver, exp, mode, back, block, good) != (4, 332268407, 1, 1, 64, target)
                    or not good <= live < handoff.first_proof):
                raise ValueError(f"unexpected native checkpoint header: {live=} {good=}")
            subprocess.run([root / "decode-pair", "extract-prp-verified", str(exp), checkpoint, root], check=True)
            restored = root / f"prp-verified-{target}.bin"
            for path in [root / "stock-4279.bin", root / "balanced-4279.bin"]:
                subprocess.run(["/usr/bin/cmp", restored, path], check=True)
        print(f"Released PrMers saved live step {live} and checked step {target}. All comparisons passed.")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staged", nargs="?", type=int)
    parser.add_argument("--idle-only", action="store_true", help="wait for Mac inactivity and stop on user input")
    parser.add_argument("--accept", action="store_true", help="publish the released save after both registers match")
    args = parser.parse_args()
    if args.accept and args.staged is None:
        parser.error("--accept needs the staged step")
    signal.signal(signal.SIGTERM, lambda *_: stop.set())
    signal.signal(signal.SIGINT, lambda *_: stop.set())
    status = crosscheck(args.staged, args.idle_only)
    if status == 0 and args.accept:
        handoff.accept(args.staged, args.staged + handoff.block)
    sys.exit(status)
