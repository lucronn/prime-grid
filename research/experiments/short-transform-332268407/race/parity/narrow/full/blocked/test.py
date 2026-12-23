"""Time the 2048 x 2048 variant on the inputs from the earlier verified replay."""
import fcntl
import json
import math
from pathlib import Path
import re
from statistics import median
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import run
from run import digest, guarded_run, idle_search, require, work


def compare():
    reference = json.loads((here.parent/"timing.json").read_bytes())
    require(reference["exponent"]==332268407, "incorrect reference")
    require(all(digest(here.parent/name)==sha for name,sha in reference["sha256"].items()),
            "five-pass reference changed")
    inputs = [work/f"gmp-{s}.bin" for s in (15479,15543)]
    require({p.name:digest(p) for p in inputs}==reference["reference_sha256"], "GMP file changed")
    files = ("build.py","test.py","fft.metal","blocked.metal","transform.metal","carry.metal",
             "measure.mm","measure","../values.h","../timing.json")
    hashes = {name:digest(here/name) for name in files}
    log = guarded_run([here/"measure",*inputs],here)
    print(log,flush=True)
    require(all(digest(here/name)==sha for name,sha in hashes.items()), "benchmark changed")
    passes = [line for line in log.splitlines() if line.startswith("PASS ")]
    require(passes==["PASS reduction 2046820351 4096","PASS reduction 2063597567 4096",
                     "PASS reduction 2147483647 4096","PASS single GMP","PASS 64 GMP"],
            "incomplete validation")
    require([line for line in log.splitlines() if line.startswith("GUARDS ")]==["GUARDS 0 0"]*9,
            "guard failure")
    stages = re.findall(r"^STAGE (\d+) ([0-9.]+)$",log,re.M)
    groups = re.findall(r"^GROUP (\d+) ([0-9.]+) ([0-9.]+)$",log,re.M)
    require([int(i) for i,t in stages]==list(range(11)), "missing stage")
    require([int(i) for i,t,w in groups]==list(range(8)), "missing group")
    single = [float(t) for _,t in stages]
    gpu = [float(t) for _,t,_ in groups]
    wall = [float(w) for _,_,w in groups]
    require(all(math.isfinite(t) and t>0 for t in single+gpu+wall), "bad samples")
    (here/"timing.log").write_text(log)
    hashes["timing.log"] = digest(here/"timing.log")
    result = dict(device=log.splitlines()[0], exponent=reference["exponent"], origin=15479, end=15543,
                  gmp_verified_after=[1,64], reduction_checks=3*4096, guard_flags=0, groups=8,
                  group_size=8, single_dispatch_ms=single, gpu_ms_per_square=gpu,
                  wall_ms_per_square=wall, median_ms=median(wall), median_gpu_ms=median(gpu),
                  speed_ratio_vs_five=reference["prototype"]["median_ms"]/median(wall),
                  speed_ratio_vs_baseline=reference["baseline"]["median_ms"]/median(wall),
                  reference_sha256=reference["reference_sha256"], sha256=hashes)
    print("median wall ms",result["median_ms"],"speed vs parity",result["speed_ratio_vs_baseline"])
    (here/"timing.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    with (idle_search.production/"worker.lock").open("a+") as run.lock:
        fcntl.flock(run.lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        require(idle_search.available(), "requires AC and 10 minutes idle")
        compare()
