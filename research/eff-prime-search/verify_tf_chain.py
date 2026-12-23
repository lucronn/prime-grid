"""Exercise both queued bands without starting any GPU work."""

import fcntl
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace

from tf_chain import inputs, inspect, native_active, stop_prior_work, supervise


P = 51027377
FACTOR = "77850684812475802805663"
# The pinned mfakto src/crc.c produced these for the four fixture lines.
CHECKSUMS = ["81068BAB", "32B35796", "0E154689", "F7A993C8"]


def nf(high):
    return {"worktype": "TF", "status": "NF", "exponent": P, "bitlo": high - 1,
            "bithi": high, "rangecomplete": True, "os": {"os": "macOS", "architecture": "ARM64"},
            "program": {"name": "mfakto", "version": "0.16.0-beta.5", "kernel": "cl_barrett15_82_gs_2"},
            "timestamp": "2026-12-09 04:00:00", "checksum": {"version": 1, "checksum": CHECKSUMS[high-77]}}


def record(path, obj):
    with path.open("a") as stream:
        stream.write(json.dumps(obj) + "\n")


def wait_for(predicate):
    deadline = time.monotonic() + 10
    while not predicate():
        if time.monotonic() > deadline:
            raise RuntimeError("Fixture worker did not reach expected state")
        time.sleep(.04)


def launch(root):
    return subprocess.Popen([sys.executable, "-B", "-u", __file__, "worker", str(root)],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


def finish(worker, success=True):
    output, _ = worker.communicate(timeout=10)
    assert (worker.returncode == 0) == success, output
    return output


def exercise(root, factor_case):
    for d in ["mfakto-chain", "pminus1-b10000", "pminus1-b10000-b500000", "mlucas"]:
        (root / d).mkdir()
    for high in range(77, 81):
        stage = root / f"mfakto-{high}"
        stage.mkdir()
        (stage / "worktodo.txt").write_text(f"Factor={P},{high-1},{high}\n")
        (stage / "result-fixture").write_text(json.dumps(nf(high)) + "\n")
        standin = stage / "native-fixture.zsh"
        standin.write_text("""#!/bin/zsh
set -eu
trap 'print saved > interrupted; exit 1' INT TERM
print start >> starts
if [[ -e fail-once && ! -e checkpoint ]]; then print saved > checkpoint; exit 1; fi
while [[ ! -e finish ]]; do /bin/sleep 0.05; done
/bin/cat result-fixture >> results.json.txt
: > worktodo.txt
""")
        standin.chmod(0o700)
        (stage / "mfakto").symlink_to(standin)
    worker = launch(root)
    children = [worker]
    s78, s79, s80 = [root / f"mfakto-{n}" for n in (78, 79, 80)]
    try:
        wait_for(lambda: (root / "mfakto-chain/gate.lock").exists())
        record(root / "mfakto-77/results.json.txt", nf(77))
        record(s78 / "results.json.txt", dict(nf(78), rangecomplete=False))
        record(s78 / "results.json.txt", dict(nf(78), checksum={"version": 1, "checksum": "00000000"}))
        record(s78 / "results.json.txt", dict(nf(78), exponent=P+1))
        (s79 / "fail-once").touch()
        with (s78 / "worktodo.txt.pid").open("w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            assert native_active(s78)
            record(s78 / "results.json.txt", nf(78))
            time.sleep(.2)
            assert not (s79 / "starts").exists()
        # Wake the fixture after the preceding stock process released its lock.
        (s78 / "native.log").write_text("finished\n")
        assert "before a complete result" in finish(worker, False)
        assert (s79 / "checkpoint").read_text().strip() == "saved"
        worker = launch(root)
        children.append(worker)
        wait_for(lambda: (s79 / "starts").read_text().splitlines() == ["start", "start"])
        assert finish(launch(root)) == ""
        assert not (s80 / "starts").exists()
        (s79 / "finish").touch()
        wait_for(lambda: (s80 / "starts").is_file())
        if factor_case:
            pm = root / "pminus1-b10000-b500000/native.log"
            pm.write_text("Found 2-digit factor in Stage 2: 31\n")
            assert inspect(*inputs(root, P), P)[1] is None
            if factor_case == "receipt":
                pm = pm.with_name("verified-factor.json")
                for exponent, factor in ((P+1, FACTOR), (P, "31")):
                    pm.write_text(json.dumps({"exponent": exponent, "factor": factor}, indent=2))
                    assert inspect(*inputs(root, P), P)[1] is None
                # The native checkpoint verifier writes its own multiline receipt.
                tmp = pm.with_suffix(".tmp")
                tmp.write_text(json.dumps({"exponent": P, "factor": FACTOR}, indent=2))
                tmp.replace(pm)
            else:
                with pm.open("a") as log:
                    log.write(f"Found {len(FACTOR)}-digit factor in Stage 2: {FACTOR}\n")
            assert "Verified factor" in finish(worker)
            assert (s80 / "interrupted").exists()
            receipt = json.loads((root / "mfakto-chain/verified-factor.json").read_text())
            assert receipt["factor"] == FACTOR and pow(2, P, int(FACTOR)) == 1
            assert receipt["source"] == str(pm.relative_to(root))
            pm.write_text("")
            assert "Verified factor" in finish(launch(root))
        else:
            (s80 / "finish").touch()
            assert "All four native no-factor records validated" in finish(worker)
            assert "All four native no-factor records validated" in finish(launch(root))
        assert (s80 / "starts").read_text().splitlines() == ["start"]
    finally:
        for child in children:
            if child.poll() is None:
                child.terminate()
                child.wait(timeout=10)


def retirement_fixture(root):
    calls = []
    stage = root / "mlucas"
    stage.mkdir()
    def run(cmd, **kwargs):
        calls.append(cmd)
        return SimpleNamespace(stdout=f"\tworking directory = {stage}\n\tstate = running\n", returncode=0)
    (stage / "worktodo.txt").write_text(f"Test={P+1}\n")
    stop_prior_work(root, P, root / "mfakto-79/results.json.txt", run)
    assert not calls
    (stage / "worktodo.txt").write_text(f"Test={P}\n")
    stop_prior_work(root, P, root / "mfakto-79/results.json.txt", run)
    assert [cmd[1] for cmd in calls] == ["print", "disable", "kill"]
    assert calls[-1][-2] == "SIGINT"


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "worker":
        signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
        sys.exit(supervise(Path(sys.argv[2]), P, lambda *_: None))
    for factor_case in (False, "log", "receipt"):
        with tempfile.TemporaryDirectory() as work:
            exercise(Path(work), factor_case)
    with tempfile.TemporaryDirectory() as work:
        retirement_fixture(Path(work))
    print("PASS two-band sequence, invalid rows, active native lock, retry, duplicate, completion, factor and retirement")
