"""One local PrMers continuation when the Mac is idle. Exits after one work window."""
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import re
import signal
import statistics
import struct
import subprocess
import sys
import threading
import time
from urllib.request import Request, urlopen

work = Path(__file__).resolve().parent
stage = work.parent / "prp-332268407"
sys.path.insert(0, str(stage))
import screened_prp_worker as worker
import prime_public_result

p, start_good, target = 332268407, 4599, 6647
idle_threshold, maximum_window = 600, 150
stop = threading.Event()
progress = work / "idle-next-6647.json"
save = stage / f"m_{p}.ckpt"
test_scaled = sys.argv[1:] == ["--test-scaled"]

def state(key, **kwargs):
    worker.h.write_json(progress, {"state": key, "pid": os.getpid(), "exponent": p,
        "utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "target_verified_step": target,
        "idle_seconds_required": idle_threshold, "maximum_run_seconds_before_stop_request": maximum_window,
        "test_scaled_weights": test_scaled,
        **kwargs})

def idle_seconds():
    raw = subprocess.check_output(["/usr/sbin/ioreg", "-r", "-d", "1", "-c", "IOHIDSystem"], timeout=3)
    fields = re.findall(rb'"HIDIdleTime"\s*=\s*(\d+)', raw)
    if not fields:
        raise RuntimeError("Mac idle time is unavailable")
    return min(int(field) for field in fields) / 1e9

def header():
    with save.open("rb") as file:
        version, exp, mode, backend, live, elapsed, block, good = struct.unpack("<IIIIIdII", file.read(36))
    if (version, exp, mode, backend, block) != (4, p, 1, 1, 64) or not 0 <= good <= live <= p:
        raise ValueError("unexpected native header")
    return live, good

def measure_scaled():
    """A read-only replay on the same inputs as balanced.log, inside the idle window."""
    folder = work / "scaled"
    binary = folder / "probe"
    log = folder / "benchmark.log"
    if worker.h.digest(binary) != "7307652e234259e66dd5f4c79ed47ad6e2d194f949d43288ce81969a6346c98d":
        return {"status": "skipped", "reason": "benchmark executable changed"}
    start = time.monotonic()
    with log.open("wb") as output, subprocess.Popen(
            [binary, work, "scaled"], cwd=work, stdin=subprocess.DEVNULL, stdout=output,
            stderr=subprocess.STDOUT) as child:
        while child.poll() is None:
            if stop.wait(0.25) or time.monotonic() - start >= 45:
                child.terminate()
                return {"status": "interrupted" if stop.is_set() else "time_limit"}
    lines = log.read_text(errors="replace").splitlines()
    samples = [float(line.split()[-1]) for line in lines if line.startswith("TIMING ")]
    if child.returncode or len(samples) != 7 or "PASS scaled step 4279" not in lines:
        return {"status": "failed", "exit_code": child.returncode}
    return {"status": "matched_released_step_4279", "ms_per_square": samples,
            "median_ms_per_square": statistics.median(samples)}

def run():
    live, good = header()
    if good != start_good:
        state("superseded", live=live, verified=good)
        return
    state("waiting_for_idle", live=live, verified=good)
    while not stop.is_set() and idle_seconds() < idle_threshold:
        stop.wait(20)
    if stop.is_set():
        state("stopped_before_start", live=live, verified=good)
        return
    # A manually started production worker owns its existing lock.
    with (stage / "worker.lock").open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            state("production_worker_already_running")
            return
        if header() != (live, good) or any(worker.native_active(stage.parent/f"mfakto-{b}") for b in range(77,81)):
            state("superseded")
            return
        if worker.checkpoint_step(save, p, good, 1342177320) != live:
            raise ValueError("native checkpoint failed validation before resume")
        binary_dir = stage.parent / "prmers-ll"
        if any(worker.h.digest(binary_dir/name) != value for name, value in worker.h.RUNTIME.items()):
            raise ValueError("installed native runtime has changed")
        public = prime_public_result.lookup(stage, p)
        if public:
            worker.retire_public(stage, p, public)
            state("public_result", report=public)
            return
        url = f"https://www.mersenne.org/assignments/?exp_lo={p}&exp_hi={p}&f=j"
        with urlopen(Request(url, headers={"User-Agent":"Mersenne research status check"}), timeout=10) as reply:
            assignments = json.load(reply)
        if assignments["results_count"] != 0:
            state("public_assignment", results_count=assignments["results_count"])
            return
        if idle_seconds() < idle_threshold or stop.is_set():
            state("stopped_before_start", live=live, verified=good)
            return
        native_log = stage / "production.log"
        offset = native_log.stat().st_size
        began = time.monotonic()
        reason = ["user_stop"]
        def watch():
            pending = b""
            try:
                with native_log.open("rb") as output:
                    output.seek(offset)
                    while not stop.wait(1):
                        pending = (pending + output.read())[-32768:]
                        if f"Check passed! iter={target}".encode() in pending:
                            reason[0] = "target_check"
                        elif idle_seconds() < idle_threshold:
                            reason[0] = "Mac in use"
                        elif time.monotonic() - began >= maximum_window:
                            reason[0] = "time limit"
                        else:
                            continue
                        break
            except (OSError, RuntimeError, subprocess.SubprocessError) as exc:
                reason[0] = f"idle monitor unavailable: {exc}"
            finally:
                stop.set()
        trial = None
        monitor = threading.Thread(target=watch, daemon=True)
        monitor.start()
        try:
            if test_scaled and not stop.is_set():
                state("testing_scaled_weights", live=live, verified=good)
                try:
                    trial = measure_scaled()
                except (OSError, ValueError, subprocess.SubprocessError) as exc:
                    trial = {"status": "failed", "error": str(exc)}
                worker.h.write_json(work / "scaled" / "gpu-result.json", trial)
            if not stop.is_set() and idle_seconds() >= idle_threshold:
                state("running", live=live, verified=good, started_idle_seconds=round(idle_seconds()),
                      scaled_trial=trial)
                public = worker.native_run(stage, p, binary_dir/"prmers", live, lock.fileno(), stop)
            elif not stop.is_set():
                reason[0] = "Mac in use"
            if public:
                worker.retire_public(stage, p, public)
                reason[0] = "public result"
        finally:
            stop.set()
            monitor.join()
        live, good = header()
        if worker.checkpoint_step(save, p, start_good, 1342177320) != live:
            raise ValueError("saved native checkpoint failed validation")
        state("finished", live=live, verified=good, reason=reason[0],
              elapsed_seconds=round(time.monotonic() - began, 2), scaled_trial=trial)

if __name__ == "__main__":
    signal.signal(signal.SIGTERM, lambda *_: stop.set())
    signal.signal(signal.SIGINT, lambda *_: stop.set())
    with (work / "idle-next.lock").open("a+") as exclusive:
        fcntl.flock(exclusive, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            run()
        except Exception as exc:
            state("failed", detail=str(exc))
            raise
