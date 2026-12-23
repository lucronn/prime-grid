"""Short, idle-only M4 square comparison. Never start or advance the search."""
import fcntl
import json
import math
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import time

from baseline import digest, run_baseline

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[3]))
import idle_search

work = here.parents[3] / "idle-stream"


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def guarded_run(args, cwd):
    require(idle_search.available(), "requires AC and 10 minutes idle")
    start = time.monotonic()
    with subprocess.Popen(["nice", "-n", "18", *args], cwd=cwd, pass_fds=(lock.fileno(),),
                          stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True) as proc:
        try:
            while True:
                try:
                    out, _ = proc.communicate(timeout=0.5)
                    break
                except subprocess.TimeoutExpired:
                    require(time.monotonic()-start < 25 and idle_search.available(),
                            "end of benchmark window")
        finally:
            if proc.poll() is None:
                proc.kill()
        if proc.returncode:
            print(out[-2200:], flush=True)
            raise SystemExit(proc.returncode)
    return out


def parse(log):
    lines = log.splitlines()
    require(lines[0].startswith("DEVICE "), "missing device")
    require([s for s in lines if s.startswith("PASS ")] == [
        "PASS reduction 2046820351 4096", "PASS reduction 2063597567 4096",
        "PASS reduction 2147483647 4096", "PASS single GMP", "PASS 64 GMP"
    ], "missing validation")
    require([s for s in lines if s.startswith("GUARDS ")] == ["GUARDS 0 0"]*9,
            "parity or range failure")
    stages = re.findall(r"^STAGE (\d+) ([0-9.]+)$", log, re.M)
    groups = re.findall(r"^GROUP (\d+) ([0-9.]+) ([0-9.]+)$", log, re.M)
    require([int(k) for k, _ in stages] == list(range(17)), "missing stage")
    require([int(k) for k, _, _ in groups] == list(range(8)), "missing sample")
    times = [float(ms) for _, ms in stages]
    gpu = [float(ms) for _, ms, _ in groups]
    wall = [float(ms) for _, _, ms in groups]
    require(all(math.isfinite(t) and t>0 for t in times+gpu+wall), "bad timing")
    parts = {name: sum(times[i:15:5]) for i, name in enumerate(
        ["weight_outer", "middle", "inner_square", "inverse_middle", "inverse_unweight"])}
    parts["reconstruct_carry"] = times[15]+times[16]
    return dict(device=lines[0][7:], single_dispatch_ms=times, single_totals_ms=parts,
                gpu_ms_per_square=gpu, wall_ms_per_square=wall, median_ms=median(wall),
                median_gpu_ms=median(gpu), reduction_checks=3*4096, guard_flags=0,
                gmp_verified_after=[1,64])


def run():
    controls = json.loads((work/"gmp-control.json").read_bytes())
    require(controls["exponent"] == 332268407, "wrong exponent")
    inputs = [work/f"gmp-{step}.bin" for step in (15479,15543)]
    hashes = {p.name: digest(p) for p in inputs}
    for step in (15479,15543):
        require(hashes[f"gmp-{step}.bin"] == controls["checks"][str(step)]["hashes"]["x"],
                "invalid GMP reference")
    files = ("transform.metal","carry.metal","values.h","measure.mm","measure","baseline.py","run.py")
    sources = {f: digest(here/f) for f in files}
    log = guarded_run([here/"measure", *inputs], here)
    prototype = parse(log)
    print(log, flush=True)
    baseline, history = run_baseline(guarded_run)
    expected = json.loads((here.parents[1]/"stream.json").read_bytes())
    require(baseline["binary_sha256"]==expected["worker_sha256"], "baseline changed")
    require(all(digest(here/f)==value for f,value in sources.items()), "benchmark changed")
    record = dict(exponent=332268407, origin=15479, end=15543, group_size=8, groups=8,
                  prototype=prototype, baseline=baseline, reference_sha256=hashes,
                  speed_ratio=baseline["median_ms"]/prototype["median_ms"])
    print("median wall ms per square",prototype["median_ms"],"baseline",baseline["median_ms"],
          "ratio",record["speed_ratio"])
    for name, data in (("timing.log", log), ("baseline.log", history)):
        (here/name).write_text(data)
        sources[name] = digest(here/name)
    record["sha256"] = sources
    (here/"timing.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__ == "__main__":
    with (idle_search.production/"worker.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        require(idle_search.available(), "requires AC and 10 minutes idle")
        run()
