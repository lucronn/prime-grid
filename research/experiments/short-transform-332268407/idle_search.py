"""Resume the screened PRP on idle, AC-powered Mac GPU time up to the first proof interval."""
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import select
import signal
import subprocess
import sys
import threading
import time

root = Path(__file__).resolve().parent
work = root / "idle-stream"
p = 332268407
production = root.parent / f"prp-{p}"
sys.path[:0] = [str(production), str(root.parent / "mfakto-78")]
import screened_prp_worker as worker
from prmers_handoff import digest, write_json

probe = root / "scaled/idle-probe"
binary_sha = "da6bbd3eb5db33c6fa0a9f364d07c5e8fa52aab1fda43e8c8bd8f76690b108a3"
transfer_sha = "60c3c46f1f21737baa35e1947919f603c120280609a35cb1fca6340f8e0ce253"
anchor, interval, target = 15479, 2048, 2589815
native = production / f"m_{p}.ckpt"
stop = threading.Event()


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def status(state, **data):
    record = dict(state=state, exponent=p, utc=worker.ll_terminal.utc(), pid=os.getpid(), **data)
    write_json(work / "state.json", record)
    print(record, flush=True)


def ac_power():
    return b"AC Power" in subprocess.check_output(["/usr/bin/pmset", "-g", "batt"], timeout=4)


def available():
    raw = subprocess.check_output(["/usr/sbin/ioreg", "-r", "-d", "1", "-c", "IOHIDSystem"], timeout=3)
    times = re.findall(rb'"HIDIdleTime"\s*=\s*(\d+)', raw)
    return bool(times) and min(map(int, times)) >= 600_000_000_000 and ac_power() and not stop.is_set()


def wait_for_idle(next_action):
    status("waiting_for_idle", next_action=next_action, idle_seconds=600, ac_required=True)
    while not stop.is_set():
        if available():
            return True
        stop.wait(12)
    return False


def release_check(staged):
    checked = staged + 64
    receipt = production / f"accelerated-resume-{checked}.json"
    while not receipt.exists():
        if not wait_for_idle(f"PrMers check at {checked}"):
            return False
        if staged == anchor - 64:
            require(digest(root / f"release-after-short-{staged}/transfer.json") == transfer_sha,
                    "unexpected Colab transfer")
        status("checking_with_release", step=checked)
        args = [sys.executable, "-B", "-u", root / "stock-crosscheck.py", str(staged), "--idle-only", "--accept"]
        with subprocess.Popen(args, cwd=root) as child:
            try:
                while child.poll() is None and not stop.wait(2) and ac_power():
                    pass
            finally:
                if child.poll() is None:
                    child.terminate()
                code = child.wait()
        if stop.is_set():
            return False
        if code == 75:
            continue
        require(code == 0 and receipt.exists(), f"release check failed at {checked}, exit {code}")
    item = json.loads(receipt.read_bytes())
    require(item["verified_step"] == checked and item["exponent"] == p
            and item["production_checkpoint_sha256"] == digest(native), "unexpected production save")
    return True


def pair_paths(step, stem="segment"):
    return {"x": work / f"{stem}-{step}.bin", "d": work / f"{stem}-product-{step}.bin"}


def fingerprints(step, stem="segment"):
    values = {}
    for role, path in pair_paths(step, stem).items():
        require(path.stat().st_size == (p + 7) // 8, f"unexpected size for {path.name}")
        with path.open("rb") as stream:
            require(stream.read(1)[0] < 128, f"invalid high bit for {path.name}")
        values[role] = digest(path)
    return values


def origin():
    receipt = production / f"accelerated-resume-{anchor}.json"
    item = json.loads(receipt.read_bytes())
    transfer = root / f"release-after-short-{anchor-64}/transfer.json"
    require(digest(transfer) == transfer_sha, "prior transfer changed")
    known = json.loads(transfer.read_bytes())["next_sha256"]
    require(item["exponent"] == p and item["verified_step"] == anchor
            and item["canonical_verified_sha256"] == known
            and item["proof_power"] == 7 and target + 64 < item["first_required_proof_step"],
            "the native anchor is incompatible")
    return dict(step=anchor, hashes={"x": known["residue"], "d": known["product"]},
                predecessor_sha256=item["production_checkpoint_sha256"], runtime_seconds=0.0)


def link(head):
    return hashlib.sha256(json.dumps(head, sort_keys=True, allow_nan=False).encode()).hexdigest()


def load_head():
    """A valid register pair alone cannot prove which iteration produced it."""
    head = origin()
    for path in sorted(work.glob("checked-*.json")):
        entry = json.loads(path.read_bytes())
        end = head["step"] + interval
        require(path.name == f"checked-{end:09d}.json" and entry["step"] == end <= target
                and entry["start"] == head["step"] and entry["previous"] == link(head)
                and entry["predecessor_sha256"] == head["predecessor_sha256"]
                and entry["source_sha256"] == binary_sha and set(entry["hashes"]) == {"x", "d"}
                and head["runtime_seconds"] < entry["runtime_seconds"] < math.inf,
                f"broken step history at {path.name}")
        head = entry
    require(fingerprints(head["step"]) == head["hashes"], "stored register pair differs from history")
    return head


def prepare():
    original = origin()
    require(digest(native) == original["predecessor_sha256"] and digest(probe) == binary_sha,
            "native checkpoint or transform changed")
    for key, path in pair_paths(anchor).items():
        if not path.exists():
            prefix = "product-" if key == "d" else ""
            source = root / f"prp-verified-{prefix}{anchor}.bin"
            require(digest(source) == original["hashes"][key], "released register changed")
            os.link(source, path)
    head = load_head()
    if head["step"] == anchor:
        check = json.loads((work / "gmp-control.json").read_bytes())
        require(check["exponent"] == p and check["start"] == anchor - 64
                and check["checks"][str(anchor)]["hashes"] == original["hashes"]
                and check["checks"][str(anchor + 64)]["hashes"] == fingerprints(anchor + 64, "gmp"),
                "independent CPU controls disagree")
    return head


def commit(head, elapsed):
    start = head["step"]
    end = start + interval
    for path in pair_paths(end).values():
        with path.open("rb") as stream:
            os.fsync(stream.fileno())
    entry = dict(start=start, step=end, previous=link(head), predecessor_sha256=head["predecessor_sha256"],
                 runtime_seconds=head["runtime_seconds"] + elapsed, source_sha256=binary_sha, hashes=fingerprints(end))
    path = work / f"checked-{end:09d}.json"
    require(not path.exists(), "previously committed interval")
    write_json(path, entry)
    directory = os.open(work, os.O_RDONLY)
    try:
        os.fsync(directory)
    finally:
        os.close(directory)
    # Keep the latest two pairs plus the native anchor and all check receipts.
    if start - interval > anchor:
        for old in pair_paths(start - interval).values():
            old.unlink(missing_ok=True)
    status("checked", step=end, elapsed_seconds=round(elapsed, 3))
    return entry


def run_transform(head, lockfd, comparison=False):
    start = head["step"]
    if comparison:
        args = [probe, work, "advance", "portable", str(target), "1"]
        output = (work / "comparison.log").open("wb")
    else:
        args = [probe, work, "stream", str(start), str(target)]
        if start == anchor:
            args.append("gmp-control")
        output = (work / "transform.log").open("ab")
    status("checking_last_block" if comparison else "running", step=start, target=target)
    with output, subprocess.Popen(args, cwd=work, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, pass_fds=(lockfd,), bufsize=0) as child:
        try:
            pending = b""
            expected = ["PASS restored residue", "PASS restored Gerbicz product"]
            if start == anchor:
                expected.extend(["PASS GMP residue", "PASS GMP product"])
            began = check_at = time.monotonic()
            while True:
                end = start + (64 if comparison else interval)
                expected.extend(["PASS cumulative base-3 Gerbicz identity", f"PASS checked segment {start}..{end}"])
                while expected:
                    now = time.monotonic()
                    if now >= check_at:
                        if not available():
                            return False
                        check_at = now + 0.75
                    if now - began > 420:
                        raise TimeoutError(f"transform did not finish the interval at {end}")
                    if not select.select([child.stdout], [], [], 0.25)[0]:
                        continue
                    chunk = os.read(child.stdout.fileno(), 8192)
                    require(chunk, f"transform exited before validating {end}")
                    output.write(chunk)
                    output.flush()
                    pending += chunk
                    while b"\n" in pending:
                        raw, pending = pending.split(b"\n", 1)
                        line = raw.decode().strip()
                        if line.startswith("PASS "):
                            require(expected and expected.pop(0) == line, f"unexpected result {line}")
                if not comparison:
                    head = commit(head, time.monotonic() - began)
                if end >= target:
                    child.stdin.close()
                    require(child.wait(timeout=30) == 0, "transform failed on finalization")
                    return True
                if not available():
                    return False
                start = end
                began = time.monotonic()
                child.stdin.write(b"continue\n")
        finally:
            if child.poll() is None:
                child.terminate()
                try:
                    child.wait(timeout=8)
                except subprocess.TimeoutExpired:
                    child.kill()
                    child.wait()


def advance():
    with (production / "worker.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if any(worker.native_active(root.parent / f"mfakto-{b}") for b in range(77, 81)):
            return False
        public = worker.prime_public_result.lookup(production, p)
        if public:
            worker.retire_public(production, p, public)
            return False
        head = prepare()
        if head["step"] < target:
            if not available() or not run_transform(head, lock.fileno()):
                return False
            head = load_head()
        require(head["step"] == target, "incomplete stream")
        if not available() or not run_transform(head, lock.fileno(), comparison=True):
            return False
        hashes = {f"{key}-{step}.bin": value for step in (target, target + 64)
                  for key, value in fingerprints(step).items()}
        write_json(work / "handoff.json", dict(exponent=p, anchor=anchor, target=target,
                   predecessor_sha256=head["predecessor_sha256"], runtime_seconds=head["runtime_seconds"],
                   source_sha256=binary_sha, hashes=hashes))
    return True


def main():
    if (production / "determination.json").exists():
        return "public_result"
    if (production / f"accelerated-resume-{target+64}.json").exists():
        return "finished"
    if not release_check(anchor - 64):
        return "stopped"
    while not stop.is_set():
        control = worker.h.read_json(work / "gmp-control.json") or {}
        if str(anchor + 64) in control.get("checks", {}):
            break
        status("waiting_for_cpu_control", step=anchor+64)
        stop.wait(30)
    staged = root / f"release-after-short-{target}/transfer.json"
    while not staged.exists():
        if not wait_for_idle("continue checked PRP"):
            return "stopped"
        if advance():
            subprocess.run([sys.executable, "-B", root / "stage-handoff.py", native, str(target), "--stream"],
                           cwd=root, check=True)
        elif (production / "determination.json").exists():
            return "public_result"
        else:
            stop.wait(10)
    return "finished" if release_check(target) else "stopped"


if __name__ == "__main__":
    for sig in (signal.SIGINT, signal.SIGTERM):
        signal.signal(sig, lambda *_: stop.set())
    with (work / "supervisor.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            status(main())
        except Exception as exc:
            status("failed", detail=str(exc))
            raise
