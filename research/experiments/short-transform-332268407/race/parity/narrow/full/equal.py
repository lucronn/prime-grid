"""Warm eight, reset, and measure 64 modular squares. Reverse the trial order."""
import fcntl
import json
import math
from pathlib import Path
import re
from statistics import median
from tempfile import TemporaryDirectory

import run
from run import guarded_run, require, work, digest, idle_search

here = Path(__file__).resolve().parent
parity = here.parents[1]
prpll = parity.parent/"checked-prpll"
base = "parity"
order = [base,"five","three"]


def build(out):
    src = prpll/"src"
    worker = (parity/"worker.cpp").read_text()
    marker = "    void restore(unsigned start) {"
    require(worker.count(marker)==1,"worker interface changed")
    # CheckedBlock owns the input register and the parity argument bindings.
    methods = """
    void prepareReplay() {
        if (gpu.useLongCarry || gpu.wantROE) throw std::runtime_error("unsupported carry path");
        gpu.kfftP.setFixedArgs(3,a);
    }
    void loadReplay(const Words& input) { gpu.writeIn(gpu.bufData,input); }
    void replay(unsigned count) { squares(gpu.bufData,count); }
"""
    (out/"equal_worker.h").write_text(worker.replace(marker,methods+marker))
    objects = sorted(p for p in (prpll/"build-metal").glob("*.o") if p.name not in ("bundle.o","main.o"))
    options = ["clang++","-O3","-std=c++20","-isystem","/opt/homebrew/include"]
    libs = ["-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","Metal","-framework","Foundation"]
    guarded_run([*options,"-DNDEBUG","-flto","-DMETAL_BACKEND","-I"+str(src),"-I"+str(src/"metal"),"-I"+str(out),
                 "equal.cpp",parity/"bundle.o",*objects,*libs,"-o",out/base],here)
    for name in order[1:]:
        defines = ["-DBLOCKED"] if name=="three" else []
        guarded_run([*options,"-I.","-fobjc-arc",*defines,"equal.mm",*libs,"-o",out/name],here)
    return objects


def compare(out):
    runs = []
    logs = []
    dirs = {base:out,"five":here,"three":here/"blocked"}
    receipts = [here/"timing.json",here/"blocked"/"timing.json"]
    refs = [json.loads(p.read_bytes()) for p in receipts]
    for path, data in zip(receipts,refs):
        require(all(digest(path.parent/file)==sha for file,sha in data["sha256"].items()),
                "timing inputs changed")
    inputs = [work/f"gmp-{i}.bin" for i in (15479,15543)]
    hashes = {p.name:digest(p) for p in inputs}
    require(all(data["reference_sha256"]==hashes for data in refs),"reference changed")
    objects = build(out)
    sources = [here/name for name in ("equal.cpp","equal.mm","equal.py")]
    sources.extend([parity/"worker.cpp",parity/"bundle.o",*receipts])
    sources.extend(objects)
    for method in order+order[::-1]:
        log = guarded_run([out/method,*inputs],dirs[method])
        require(log.count("PASS warmup\n")==1, "missing warmup")
        values = re.findall(r"^PASS 64 GMP ([0-9.]+)$",log,re.M)
        require(len(values)==1 and math.isfinite(float(values[0])) and float(values[0])>0, "bad trial")
        if method==base:
            require(len(re.findall(r"^PARITY \d+ 0$",log,re.M))==2, "range failure")
        else:
            require(log.count("GUARDS 0 0\n")==2, "guard failure")
        runs.append(dict(method=method,wall_ms_per_square=float(values[0])))
        print(runs[-1],flush=True)
        logs.append(f"METHOD {method}\n"+log)
    times = {name:median(r["wall_ms_per_square"] for r in runs if r["method"]==name) for name in order}
    ratios = {name:times[name]/times[base] for name in order}
    record = dict(exponent=332268407, origin=15479, end=15543, warmup=8, measured=64,
                  drain_every=8, trials=runs, median_ms=times, time_relative_to_parity=ratios,
                  inputs=hashes, binaries={name:digest(out/name) for name in order})
    print(times,ratios,flush=True)
    (here/"equal.log").write_text("".join(logs))
    sources.append(here/"equal.log")
    record["sha256"] = {str(path.relative_to(prpll.parent)):digest(path) for path in sources}
    (here/"equal.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    with (idle_search.production/"worker.lock").open("a+") as run.lock:
        fcntl.flock(run.lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        require(idle_search.available(),"requires AC and 10 minutes idle")
        with TemporaryDirectory(dir=here) as tmp:
            compare(Path(tmp))
