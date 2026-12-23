"""Offline by default. A repeated --run only reconciles this allocation."""
import fcntl
import json
import os
import signal
import sys

import assemble
from assemble import HERE, RACE

sys.path.insert(0,str(RACE/"cofactor/wide/cuda"))
import controller


class ColdStart(controller.transport.Colab):
    def remote(self,active,code,seconds):
        # Only the first call waits for the new kernel to come online.
        if "TF_WATCHDOG_ARMED" in code:
            seconds = 65
        return super().remote(active,code,seconds)


def main():
    assemble.require(sys.argv[1:] in ([],["--run"],["--retry-start"]),
                     "usage: launch.py [--run | --retry-start]")
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_:sys.exit(128))
    controller.name = "eff-phi10-timing"
    controller.runtime = 225
    controller.ceiling = 1.32
    controller.interval_count = 4
    controller.ledger_file = HERE/"budget.json"
    controller.result_file = HERE/"result.json"
    if not sys.argv[1:]:
        files = assemble.checked()
        print(len(files),"files",len(controller.encode(files)),"encoded bytes")
        print("runtime",controller.runtime,"seconds at up to",controller.ceiling,"CU/hour")
        return
    with (HERE/"lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if sys.argv[1:] == ["--retry-start"]:
            previous = json.loads(controller.ledger_file.read_bytes())
            controller.ledger_file = HERE/"retry.json"
            if not controller.ledger_file.exists():
                record, = previous["history"]
                assemble.require(previous["active"] is None and
                                 controller.transport.idle(record["release_meter"]) and
                                 not controller.result_file.exists(),"original session unresolved")
                controller.runtime -= int(record["released"]-record["started"])+1
                assemble.require(controller.runtime>=150, "insufficient time left")
                controller.transport.Colab = ColdStart
        controller.run({} if controller.ledger_file.exists() else assemble.checked())


if __name__=="__main__":
    main()
