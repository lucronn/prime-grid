"""Replay the 64-point comparison with the same canonical difference as the large kernels."""
import fcntl
import json
import re
from statistics import median
from tempfile import TemporaryDirectory
from pathlib import Path

import run
from run import guarded_run, idle_search, require, digest, here

parent = here.parent


def verify():
    old = json.loads((parent/"timing.json").read_bytes())
    require(all(digest(parent/name)==sha for name,sha in old["sha256"].items()),"control changed")
    src = (parent/"butterfly.metal").read_text()
    pattern = "    return mont31<Q>(ulong(a.x+a.y)*(a.x+Q-a.y), ulong(2*a.x)*a.y);"
    require(src.count(pattern)==1,"wrong source")
    fixed = src.replace(pattern,"""    uint d = a.x - a.y;
    return mont31<Q>(ulong(a.x+a.y)*min(d,d+Q), ulong(2*a.x)*a.y);""")
    with TemporaryDirectory(dir=here) as tmp:
        copy = Path(tmp)/"butterfly.metal"
        copy.write_text(fixed)
        code_hash = digest(copy)
        log = guarded_run([parent/"measure"],tmp)
    results = {}
    for passes in (1,2,4):
        row = {}
        for name in ("mersenne61","pair32","pair31"):
            require(log.count(f"PASS {passes} {name} 128 distinct transforms, 1048576 outputs")==2,
                    "CPU control failed")
            items = re.findall(rf"^MS {passes} (\d+) {name} ([0-9.]+)$",log,re.M)
            require([int(i) for i,t in items]==list(range(12)), "incomplete timings")
            times = [float(t) for i,t in items]
            require(all(0<t<100 for t in times),"invalid timing")
            row[name] = times
        ratios = [a/b for a,b in zip(row["mersenne61"],row["pair31"])]
        results[passes] = dict(median_ms={k:median(v) for k,v in row.items()},
                               median_ratio=median(ratios),wins=sum(r>1 for r in ratios))
    (here/"tiny.log").write_text(log)
    files = ("tiny.py","tiny.log","run.py","../timing.json")
    receipt = dict(device=log.splitlines()[0],samples=12, passes=results, shader_sha256=code_hash,
                   sha256={f:digest(here/f) for f in files})
    (here/"tiny.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(results)


if __name__=="__main__":
    with (idle_search.production/"worker.lock").open("a+") as run.lock:
        fcntl.flock(run.lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        verify()
