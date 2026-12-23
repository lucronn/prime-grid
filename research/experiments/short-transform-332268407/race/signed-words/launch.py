"""Bounded T4 comparison and complete grid with independent reverse traversal."""
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"cofactor/wide/cuda"))
import controller
from controller import require, transport
import control

capture = controller.capture


def sources():
    return {name:(HERE/name).read_text() for name in ("sieve.hpp", "run.cu", "remote.py")}


def check():
    require(control.run() == json.loads((HERE/"control.json").read_bytes()), "Python controls differ")
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder)/"check"
        subprocess.run(["clang++","-std=c++17","-O2","-Wall","-Wextra","-Werror",
                        str(HERE/"check.cpp"),"-o",str(binary)], check=True, timeout=20)
        result = subprocess.check_output([str(binary)], text=True, timeout=8).strip()
    require(result == "checked 5857280 positions and 242125 hits", "host arithmetic changed")
    return dict(check=result, sources=controller.hashes(sources()),
                tests={f:sha256((HERE/f).read_bytes()).hexdigest()
                       for f in ("control.py","check.cpp","control.json")})


def collect(client, active, files):
    from colab_cli.contents import ContentsClient
    capture(client, active, files)
    data = json.loads(controller.result_file.read_bytes())
    report = data["report"]
    require(report and report["sources"] == active["sources"] and
            0 < len(report["pieces"]) <= 9, "missing GPU report")
    session = client.state.get_session(client.name)
    require(session.endpoint == active["endpoint"], "different Colab endpoint")
    contents = ContentsClient(session)
    folder = "content/eff-mfaktc-band-" + active["notebook"]
    deadline = active["deadline"] - transport.RELEASE_RESERVE
    pending = HERE/"sieve.pending"
    with tempfile.TemporaryDirectory() as tmp, pending.open("xb") as output:
        for i,digest in enumerate(report["pieces"]):
            for attempt in range(3):
                require(time.time()+10 < deadline, "transfer timed out")
                try:
                    path = Path(tmp)/f"{i}-{attempt}"
                    contents.download(f"{folder}/piece-{i}", str(path))
                    chunk = path.read_bytes()
                    require(sha256(chunk).hexdigest()==digest, "piece digest mismatch")
                    break
                except Exception:
                    if attempt == 2:
                        raise
            output.write(chunk)
            print("received",i+1,"of",len(report["pieces"]),flush=True)
        output.flush()
        os.fsync(output.fileno())
    require(sha256(pending.read_bytes()).hexdigest()==report["archive"], "transfer digest mismatch")
    pending.replace(HERE/"sieve.zlib")


def main():
    require(sys.argv[1:] in ([], ["--check"], ["--run"]), "usage: launch.py [--check|--run]")
    os.umask(0o077)
    for sig in (signal.SIGTERM,signal.SIGHUP):
        signal.signal(sig,lambda *_:sys.exit(128))
    controller.ledger_file = HERE/"budget.json"
    controller.result_file = HERE/"result.json"
    controller.name = "eff-signed-words"
    controller.interval_count = 17
    controller.runtime = 210
    controller.capture = collect
    with (HERE/"lock").open("a+") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if sys.argv[1:]==["--run"] and controller.ledger_file.exists():
            controller.run({})
            return
        checked = check()
        path = HERE/"checked.json"
        if sys.argv[1:]==["--check"] and not path.exists():
            with path.open("x") as out:
                json.dump(checked,out,indent=2)
        require(checked == json.loads(path.read_bytes()), "run preflight again")
        print(checked["check"], flush=True)
        if sys.argv[1:]==["--run"]:
            require(not any((HERE/f).exists() for f in ("sieve.pending","sieve.zlib")),
                    "output already exists")
            controller.run(sources())


if __name__=="__main__":
    main()
