"""One bounded GPU allocation for screening and prefix timing."""
import fcntl
import os
from pathlib import Path
import signal
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]/"cofactor/wide/cuda"))
import controller
import assemble


def main():
    if sys.argv[1:] not in ([], ["--run"]):
        raise SystemExit("usage: launch.py [--run]")
    os.umask(0o077)
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    controller.ledger_file = HERE/"budget.json"
    controller.result_file = HERE/"result.json"
    controller.name = "eff-normalized-proof"
    controller.runtime = 240
    if not sys.argv[1:]:
        files, cases, _ = assemble.checked_bundle()
        print(len(cases), "bases", len(controller.encode(files)), "encoded bytes",
              controller.runtime, "seconds including setup")
        return
    with (HERE/"lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        # A repeat invocation only reconciles the original allocation.
        controller.run({} if controller.ledger_file.exists() else assemble.checked_bundle()[0])


if __name__ == "__main__":
    main()
