"""Reuse the 72-bit experiment's bounded T4 transport with a new ledger."""
import fcntl
import json
import os
from pathlib import Path
import signal
import sys
import snapshot
import counts
import build
from build import controller, here, prior, m, require

def interval(i):
    require(0<=i<16, "invalid slice")
    lo=(1<<72)+(i<<68)
    return m.controls.interval(lo,lo+(1<<68))

def inputs():
    files=build.bundle()
    control=json.loads((here/"checked.json").read_bytes())
    require(control["comparisons"]==71408 and controller.hashes(files)==control["sources"],
            "unverified arithmetic")
    current=snapshot.inspect()
    require(current==json.loads((here/"snapshot/delta.json").read_bytes()),"archive changed")
    previous=json.loads((prior/"audit.json").read_bytes())
    last=previous["parts"][-1]
    require(previous["sha256"]==m.digest(prior/"result.json") and not previous["totals"]["divisors"]
            and last["last"]+1==interval(0)[0] and current["word"]==previous["source"]["word"]
            and (previous["source"]["b1"],previous["source"]["b2"])==(m.controls.B1,m.controls.B2),
            "invalid trial-factor continuation")
    for i in range(16):
        first,last=interval(i)
        require(counts.lookup(first,last)[4]==last//(m.controls.B2+1)
                and last<m.controls.B1**2,"unsupported range")
    return files

def run():
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_: sys.exit(128))
    controller.name="eff-archive-73"
    controller.interval_count=16
    controller.ledger_file=here/"budget.json"
    controller.result_file=here/"result.json"
    with (here/"lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        controller.run({} if controller.ledger_file.exists() else inputs())

if __name__=="__main__":
    if sys.argv[1:]==["--run"]:
        run()
    else:
        print("checked", len(inputs()), "build inputs and", 16, "intervals")
