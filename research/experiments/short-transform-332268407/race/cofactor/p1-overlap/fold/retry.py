"""Recover one lost job within the original T4 time and compute limit."""
import fcntl
import io
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tarfile
import tempfile
from threading import Event

import exercise
from exercise import HERE, P, controller, pilot, read, references, require, run_pair

RETRY = HERE/"retry"
LIMIT_SECONDS = 508


def driver():
    # The previous session retained the native digest but not the bytes.
    # The remote monitor checks the new complete register against that digest.
    main = exercise.driver()
    start = main.index('    if (loadValue("../native/x.bin")')
    end = main.index("    auto second = Stage2::run", start)
    return main[:start] + "    std::fflush(stdout);\n" + main[end:]


def package(path):
    from confirm import first
    original = read(exercise.REPORT)
    ref = references()
    native = first(original["native"],ref["seeds"][1])
    require(original["running"] == f"{P} stage 2" and not original["trials"],"not a partial run")
    ref["native_hash"] = native["sha256"]
    base = path.parent/"original.tar.gz"
    exercise.package(base)
    changed = {"src/main.cpp":driver().encode(),"seed.json":json.dumps(ref).encode(),
               "comparison.py":(HERE/"remote.py").read_bytes()}
    with tarfile.open(base) as src, tarfile.open(path,"w:gz") as out:
        for member in src:
            if member.name not in changed:
                out.addfile(member,src.extractfile(member))
        for name,data in changed.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            out.addfile(info,io.BytesIO(data))
    require(path.stat().st_size < (5<<20),"archive too large")


def measure(client,active,archive):
    from colab_cli import contents
    contents.REQUEST_TIMEOUT = (7,15)
    pilot.measure_gpu(client,active,archive)
    require(read(controller.RESULT).get("done"),"GPU run incomplete")
    run_pair.HERE = RETRY
    run_pair.OUT = controller.RESULT
    run_pair.INPUTS = (P,)
    run_pair.collect(client,active,Event())
    for name in ("x","acc"):
        require((RETRY/f"{P}-{name}.bin").stat().st_size == (P+7)//8,"short export")


def run(archive):
    budget = read(exercise.BUDGET)
    used = max(budget["metered"],budget["elapsed_estimate"])
    require(budget["active"] is None and used+LIMIT_SECONDS*controller.RATE/3600 <= 0.44,
            "insufficient remaining budget")
    controller.HERE = RETRY
    controller.NAME = "eff-recover-340127537"
    controller.LEDGER = RETRY/"budget.json"
    controller.RESULT = RETRY/"report.json"
    controller.DURATION = LIMIT_SECONDS
    # Allow 120 seconds for release after the provider-side watchdog deadline.
    pilot.transport.RELEASE_RESERVE = 120
    controller.PLANS = []
    controller.measure = measure
    with (HERE/"fold.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller.run(archive)


if __name__ == "__main__":
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_: sys.exit(128))
    with tempfile.TemporaryDirectory() as work:
        archive = Path(work)/"source.tar.gz"
        package(archive)
        if sys.argv[1:] == ["--check"]:
            with tarfile.open(archive) as tar:
                tar.extractall(path=work,filter="data")
            for src in [RETRY/"remote.py",Path(work)/"comparison.py",Path(work)/"pair_worker.py"]:
                compile(src.read_bytes(),str(src),"exec")
            subprocess.run(["nice","-n","18","clang++","-std=c++20","-DMETAL_BACKEND","-Isrc/metal",
                            "-fsyntax-only","src/main.cpp"],cwd=work,check=True)
            print("Checked retry. Archive bytes",archive.stat().st_size)
        elif sys.argv[1:] == ["--run"]:
            run(archive)
        else:
            raise SystemExit("usage: retry.py [--check | --run]")
