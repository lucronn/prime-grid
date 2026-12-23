"""Run short, counterbalanced isolated 64-point transforms when idle on AC."""
import fcntl
import hashlib
import json
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[2]))
import idle_search


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


with (idle_search.production / "worker.lock").open("a+") as lock:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if not idle_search.available():
        raise SystemExit("requires AC and 10 minutes idle")
    start = time.monotonic()
    with subprocess.Popen(["nice", "-n", "18", "./measure"], cwd=here, pass_fds=(lock.fileno(),),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as proc:
        try:
            while True:
                try:
                    log, _ = proc.communicate(timeout=0.5)
                    break
                except subprocess.TimeoutExpired:
                    if time.monotonic()-start > 15 or not idle_search.available():
                        raise RuntimeError("end of benchmark window")
        finally:
            if proc.poll() is None:
                proc.kill()
    if proc.returncode:
        print(log[-1500:])
        raise SystemExit(proc.returncode)

def measurements(passes, name):
    if log.count(f"PASS {passes} {name} 128 distinct transforms, 1048576 outputs") != 2:
        raise RuntimeError("incomplete control")
    items = re.findall(rf"^MS {passes} (\d+) {name} ([0-9.]+)$",log,re.M)
    if [int(i) for i,t in items] != list(range(12)) or not all(0 < float(t) < 100 for i,t in items):
        raise RuntimeError("invalid timings")
    return [float(t) for i,t in items]


results = {}
for passes in (1,2,4):
    times = {name: measurements(passes,name) for name in ("mersenne61","pair32","pair31")}
    data = {}
    for name, values in times.items():
        ratios = [x/y for x,y in zip(times["mersenne61"],values)]
        data[name] = dict(median_ms=median(values), range_ms=[min(values),max(values)],
                          median_ratio=median(ratios), wins=sum(r>1 for r in ratios))
    results[passes] = data
    print(passes,data)
(here/"timing.log").write_text(log)
record = dict(device=log.splitlines()[0], transform_length=64, distinct_transforms=128,
              points_per_dispatch=1<<20, dispatches_per_sample=8, samples=12, passes=results,
              sha256={f:digest(here/f) for f in ("measure","measure.mm","butterfly.metal","timing.log","run.py")})
(here/"timing.json").write_text(json.dumps(record,indent=2)+"\n")
