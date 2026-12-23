"""Bounded 75-bit sieve run and T4 release."""
import fcntl
import os
import signal
import sys

import ledger
from assemble import bundle, controller, here, m, prior, read, require


def inputs():
    files = bundle()
    checked = read(here/"checked.json")
    require(controller.hashes(files) == checked["sources"] and checked["powers"] == 65536
            and checked["queues"] == 128 and checked["counts"] == ledger.EXPECTED,
            "changed source or missing preflight")
    counts = ledger._ledger()
    old = read(prior/"audit.json")
    require(counts["hashes"]["b74/audit.json"] == m.digest(prior/"audit.json")
            and old["result_sha256"] == m.digest(prior/"result.json")
            and not old["hits"] and old["last"]+1 == checked["first"] == ledger.interval(0)[0]
            and checked["last"] == ledger.interval(15)[1], "wrong boundary")
    parent = read(prior.parent/"b73/snapshot/delta.json")
    row, = parent["parent"]["report"]["results"]
    require(row["exponent"] == m.p == ledger.P and row["Pm1_bound1"] == ledger.B1
            and row["Pm1_bound2"] == ledger.B2 and parent["word"] == "7F7891AA9317B6E5",
            "different published P-1 effort or archive word")
    return files


def main():
    require(sys.argv[1:] in ([],["--run"]), "usage: launch.py [--run]")
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_:sys.exit(128))
    controller.name = "eff-archive-75"
    controller.runtime = 345
    controller.interval_count = 16
    controller.ledger_file = here/"budget.json"
    controller.result_file = here/"result.json"
    if not sys.argv[1:]:
        print(len(inputs()), "checked sources", ledger.interval(0)[0], ledger.interval(15)[1])
        return
    with (here/"lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller.run({} if controller.ledger_file.exists() else inputs())


if __name__ == "__main__":
    main()
