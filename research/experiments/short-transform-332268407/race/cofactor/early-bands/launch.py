"""One T4 run, capped and released by the earlier Colab transport."""
import fcntl
import json
import os
import signal
import sys
from assemble import bundle, controller, here, recorded, require

def run():
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_: sys.exit(128))
    controller.name="eff-archive-low"
    controller.runtime=140
    controller.interval_count=9
    controller.ledger_file=here/"budget.json"
    controller.result_file=here/"result.json"
    with (here/"lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if controller.ledger_file.exists():
            controller.run({})
            return
        files=bundle()
        recorded()
        pre=json.loads((here/"checked.json").read_bytes())
        require(pre["input_cases"]==77986 and controller.hashes(files)==pre["sources"],"source mismatch")
        controller.run(files)

if __name__=="__main__" and sys.argv[1:]==["--run"]:
    run()
