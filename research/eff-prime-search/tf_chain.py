"""Finish two one-bit mfakto assignments in order, using native result files."""

import fcntl
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile

from followup import EXPONENT, PM_FACTOR, ResultEvents, complete_nf, rows, verified_factor


BANDS = range(77, 81)
P_MINUS_ONE = ("pminus1-b10000", "pminus1-b10000-b500000")


def inputs(root, exponent):
    """List result and log paths, including stages that have yet to start."""
    tf_line = re.compile(rb"M" + str(exponent).encode() + rb" has a factor:\s*(\d+)\b")
    reports = {}
    logs = {}
    for high in BANDS:
        stage = root / f"mfakto-{high}"
        reports[stage / "results.json.txt"] = high
        logs[stage / ("production.log" if high == 77 else "native.log")] = tf_line
    for name in P_MINUS_ONE:
        stage = root / name
        reports[stage / "results.txt"] = None
        logs[stage / "background.log"] = PM_FACTOR
        logs[stage / "native.log"] = PM_FACTOR
    reports[root / P_MINUS_ONE[1] / "verified-factor.json"] = None
    return reports, logs


def inspect(reports, logs, exponent):
    cleared = set()
    receipt_factor = None
    for path, high in reports.items():
        if path.name == "verified-factor.json":
            # The independent checkpoint GCD can be the only positive evidence.
            try:
                receipt = json.loads(path.read_bytes())
            except (FileNotFoundError, ValueError):
                continue
            if isinstance(receipt, dict) and receipt.get("exponent") == exponent:
                divisor = verified_factor(receipt.get("factor"), exponent)
                if divisor is not None:
                    receipt_factor = divisor, path
            continue
        for row in rows(path):
            if row.get("exponent") != exponent:
                continue
            factors = row.get("factors", [])
            if isinstance(factors, list):
                for value in factors:
                    divisor = verified_factor(value, exponent)
                    if divisor is not None:
                        return cleared, (divisor, path)
            if high is not None and complete_nf(row, exponent, high - 1):
                cleared.add(high)
    for path, pattern in logs.items():
        try:
            with path.open("rb") as stream:
                for line in stream:
                    match = pattern.search(line)
                    if match and line.endswith(b"\n"):
                        divisor = verified_factor(match[1], exponent)
                        if divisor is not None:
                            return cleared, (divisor, path)
        except FileNotFoundError:
            continue
    # Prefer the native producer's path when its output is still available.
    return cleared, receipt_factor


def native_active(stage):
    # Stock mfakto retains flock on this file throughout the process lifetime.
    try:
        with (stage / "worktodo.txt.pid").open("rb") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except FileNotFoundError:
        return False
    except BlockingIOError:
        return True
    return False


def record_factor(root, exponent, divisor, source):
    evidence = root / "mfakto-chain" / "verified-factor.json"
    payload = {"exponent": exponent, "factor": str(divisor),
               "source": str(source.relative_to(root)), "pow_2_mod_factor": 1}
    with tempfile.NamedTemporaryFile(mode="w", dir=evidence.parent, delete=False) as tmp:
        json.dump(payload, tmp, indent=2)
        tmp.write("\n")
        tmp.flush()
        os.fsync(tmp.fileno())
    os.replace(tmp.name, evidence)


def read_factor_record(root, exponent, sources):
    path = root / "mfakto-chain" / "verified-factor.json"
    if not path.is_file():
        return None
    data = json.loads(path.read_text())
    divisor = verified_factor(data.get("factor"), exponent)
    source = root / data["source"]
    if data.get("exponent") != exponent or divisor is None or source not in sources:
        raise ValueError(f"Invalid retained factor record {path}")
    return divisor, source


def stop_orphan(stage, exponent, high):
    # A native worker can survive a killed supervisor. Check its dedicated binary
    # and exact assignment before signaling the PID in mfakto's live lock.
    if not native_active(stage):
        return
    if (stage / "worktodo.txt").read_text().splitlines() != [f"Factor={exponent},{high-1},{high}"]:
        return
    pid = int((stage / "worktodo.txt.pid").read_text().strip())
    process = subprocess.run(["/bin/ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True)
    if process.stdout.strip() == str(stage / "mfakto"):
        try:
            os.kill(pid, signal.SIGINT)
        except ProcessLookupError:
            pass


def stop_prior_work(root, exponent, source, run=subprocess.run):
    """Only retire loaded jobs whose directory and single assignment still match."""
    domain = f"gui/{os.getuid()}"
    services = [
        ("mlucas", "local.eff-prime-search.mlucas", f"Test={exponent}", "SIGINT"),
        ("mfakto-77", f"local.eff-prime.tf{exponent}", f"Factor={exponent},76,77", "SIGINT"),
        ("mfakto-78", f"local.eff-prime.tf{exponent}.band78", f"Factor={exponent},77,78", "SIGTERM"),
        ("pminus1-b10000", "local.eff-prime-search.pminus1-10000",
         f"Pminus1=1,2,{exponent},-1,10000,10000", "SIGINT"),
    ]
    for directory, label, assignment, sig in services:
        stage = root / directory
        queue = stage / "worktodo.txt"
        if stage == source.parent or not queue.exists() or queue.read_text().splitlines() != [assignment]:
            continue
        target = f"{domain}/{label}"
        status = run(["/bin/launchctl", "print", target], capture_output=True, text=True)
        if status.returncode or f"working directory = {stage}" not in map(str.strip, status.stdout.splitlines()):
            continue
        run(["/bin/launchctl", "disable", target], check=True)
        if "state = running" in map(str.strip, status.stdout.splitlines()):
            sent = run(["/bin/launchctl", "kill", sig, target], capture_output=True)
            if sent.returncode:
                remaining = run(["/bin/launchctl", "print", target], capture_output=True, text=True)
                if "state = running" in map(str.strip, remaining.stdout.splitlines()):
                    raise RuntimeError(f"Could not stop {label} after verified factor")
        print(f"Retired {label} after verified divisor")


def supervise(root, exponent=EXPONENT, retire=stop_prior_work):
    reports, logs = inputs(root, exponent)
    work = root / "mfakto-chain"
    with (work / "gate.lock").open("a") as guard:
        try:
            fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 0
        events = ResultEvents([*reports, *logs])
        child = None
        active_high = None
        previous = None
        try:
            while True:
                events.refresh()
                ended = child is not None and child.poll() is not None
                cleared, factor = inspect(reports, logs, exponent)
                saved = read_factor_record(root, exponent, {*reports, *logs})
                factor = saved or factor
                if factor:
                    divisor, source = factor
                    if not saved:
                        record_factor(root, exponent, divisor, source)
                    print(f"Verified factor {divisor} from {source}")
                    retire(root, exponent, source)
                    for high in (79, 80):
                        stage = root / f"mfakto-{high}"
                        if child is not None and high == active_high:
                            if source.parent == stage:
                                child.wait()
                        elif source.parent != stage:
                            stop_orphan(stage, exponent, high)
                    return 0
                high = next((n for n in BANDS if n not in cleared), None)
                if child is not None and active_high == high and ended:
                    raise RuntimeError(f"mfakto exited {child.returncode} before a complete result for band {high}")
                if child is not None and active_high != high:
                    child.wait()
                    child = None
                if high is None:
                    print("All four native no-factor records validated through 2^80")
                    return 0
                if previous != high:
                    print(f"Awaiting complete {high}-bit result")
                    previous = high
                stage = root / f"mfakto-{high}"
                if high >= 79 and child is None and not native_active(root / f"mfakto-{high-1}") and not native_active(stage):
                    if (stage / "worktodo.txt").read_text().splitlines() != [f"Factor={exponent},{high-1},{high}"]:
                        raise RuntimeError(f"Unexpected native assignment at {stage}")
                    with (stage / "native.log").open("ab") as log:
                        child = subprocess.Popen([str(stage / "mfakto")], cwd=stage, stdout=log, stderr=subprocess.STDOUT)
                    active_high = high
                    print(f"Started {high}-bit native worker, PID {child.pid}")
                    events.watch_child(child.pid)
                    continue
                events.queue.control(None, 16, 60)
        finally:
            if child is not None and child.poll() is None:
                child.send_signal(signal.SIGINT)
                child.wait()
            events.close()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: tf_chain.py STATE_DIRECTORY")
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    sys.exit(supervise(Path(sys.argv[1]).resolve()))
