"""Run a bounded comparison and one previously uncovered interval on a Colab T4."""
import fcntl
import json
import os
import signal
import sys

import build
from build import controller, counts, here, m, prior, require

def interval(i):
    require(0 <= i < 16, "invalid slice")
    return m.controls.interval((16+i)<<69, (17+i)<<69)


def inputs():
    files = build.bundle()
    checked = json.loads((here/"checked.json").read_bytes())
    require(checked["comparisons"] == 71408 and checked["matches"] >= 8
            and controller.hashes(files) == checked["sources"], "unverified source")
    old = json.loads((prior/"audit.json").read_bytes())
    require(old["result_sha256"] == m.digest(prior/"result.json") and not old["hits"]
            and old["last"]+1 == interval(0)[0] and old["upper"] == 1<<73, "incorrect prior interval")
    info = json.loads((prior/"snapshot/delta.json").read_bytes())
    row, = info["parent"]["report"]["results"]
    require(row["exponent"]==m.p and row["Pm1_bound1"]==counts.B1 and row["Pm1_bound2"]==counts.B2
            and info["word"] == "7F7891AA9317B6E5", "archive changed")
    for size in counts.WIDTHS:
        for i in range(16):
            first, last = interval(i)
            require(counts.lookup(first,last,size)[4] == last//(counts.B2+1)
                    and last<counts.B1**2, "unsupported interval")
    return files


def run():
    os.umask(0o077)
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    controller.name = "eff-archive-74"
    controller.runtime = 300
    controller.interval_count = 16
    controller.ledger_file = here/"budget.json"
    controller.result_file = here/"result.json"
    with (here/"lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller.run({} if controller.ledger_file.exists() else inputs())


if __name__=="__main__":
    if sys.argv[1:]==["--run"]:
        run()
    else:
        print(len(inputs()), "verified sources", interval(0)[0], interval(15)[1])
