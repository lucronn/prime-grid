"""Single T4 measurement for M337223773. Defaults to offline preparation."""
import base64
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
import time
import uuid
import zlib

HERE = Path(__file__).resolve().parent
RACE = HERE.parents[1]
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
import colab_tf_band as transport
from colab_prp import HARDWARE, digest, require
from colab_prpll_tune import replace_once

LEDGER = HERE / "budget.json"
RESULT = HERE / "report.json"
NAME = "eff-prpll-leader"
RATE = 1.32
DURATION = 540
NEW, OLD = 337223773, 332268407
STANDARD = "1:512:9:1K:101"
PLANS = [(NEW, STANDARD), (OLD, STANDARD), (NEW, "4:1K:7:512:101"),
         (NEW, "2:1K:10:512:101"), (NEW, "3:1K:14:512:101")]


def package(path):
    src = RACE / "checked-prpll"
    original = RACE / "checked-prpll.cpp"
    require(digest(src / "src/main.cpp") == digest(original), "worker changed")
    includes, checked = original.read_text().split("namespace {", 1)
    checked, tail = checked.split("int run(int argc, char** argv) {")
    main = tail[tail.index("int main(int argc, char** argv) {"):]
    checked = replace_once(checked, "constexpr unsigned exponent = 332268407;", "")
    checked = replace_once(checked, "origin = 15479", "origin = phase")
    checked = replace_once(checked, "phase == 55", "(phase == 55 || phase == 29)")
    checked = replace_once(checked, "3^(2^55)", "3^(2^phase)")
    # Grant the two copies of the checked driver the same register access.
    gpu = replace_once((src / "src/Gpu.h").read_text(), "class Gpu {\n  friend struct CheckedBlock;", """
class Gpu;
namespace original { struct CheckedBlock; void timePlan(Gpu&); }
namespace leader { struct CheckedBlock; void timePlan(Gpu&); }
class Gpu {
  friend struct original::CheckedBlock;
  friend struct leader::CheckedBlock;
  friend void original::timePlan(Gpu&);
  friend void leader::timePlan(Gpu&);""")
    with tarfile.open(path, "w:gz") as tar:
        for name in ("Makefile", "genbundle.sh", "revision", "LICENSE"):
            tar.add(src / name, arcname=name)
        for file in sorted((src / "src").rglob("*")):
            if file.is_file() and file.name not in ("bundle.cpp", "main.cpp", "version.inc", "Gpu.h") and not file.name.startswith("."):
                tar.add(file, arcname=file.relative_to(src))
        for name, content in (("Gpu.h", gpu), ("includes.inc", includes), ("main.inc", main),
                              ("checked.inc", "namespace {" + checked)):
            info = tarfile.TarInfo("src/" + name)
            data = content.encode()
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
        tar.add(HERE / "driver.cpp", arcname="src/main.cpp")
        tar.add(HERE / "seed.inc", arcname="src/seed.inc")
    require(path.stat().st_size < 5 << 20, "source too large")


def measure(client, active, archive):
    from colab_cli.contents import ContentsClient
    session = client.state.get_session(NAME)
    require(session.endpoint == active["endpoint"], "allocation changed")
    folder = "content/eff-mfaktc-band-" + active["notebook"]
    cutoff = active["deadline"] - transport.RELEASE_RESERVE
    config = dict(archive=digest(archive), cutoff=cutoff, plans=PLANS)
    ContentsClient(session).upload(str(archive), folder + "/source.tar.gz")
    prefix = client.prefix(active) + f"""
import zlib
os.kill(int((folder/"armed").read_text()), 0)
(folder/"lease.tmp").write_text(str(min({cutoff!r}, time.time()+85)))
(folder/"lease.tmp").replace(folder/"lease")
"""
    script = base64.b64encode((HERE / "remote.py").read_bytes()).decode()
    setup = prefix + f"""
(folder/"remote.py").write_bytes(base64.b64decode({script!r}))
(folder/"config.json").write_text(json.dumps({config!r}))
with (folder/"driver.log").open("wb") as log:
    job = subprocess.Popen([sys.executable, "remote.py"], cwd=folder, stdin=subprocess.DEVNULL,
                           stdout=log, stderr=log, start_new_session=True, close_fds=True)
(folder/"started").write_text(str(job.pid))
print("STARTED", job.pid)
"""
    try:
        confirmation = client.remote(active, setup, 32)
    except (subprocess.TimeoutExpired, ValueError):
        confirmation = client.remote(active, prefix + """
if (folder/"started").exists():
    print("STARTED", (folder/"started").read_text())
""", 16)
    require("STARTED" in confirmation, "unconfirmed launch")
    query = prefix + """
result = folder/"report.json"
if result.is_file():
    print("REPORT "+base64.b64encode(zlib.compress(result.read_bytes())).decode())
else:
    print("BUILD", len(list((folder/"build-cuda").glob("*.o"))))
"""
    last = None
    while time.time() + 10 < cutoff:
        time.sleep(6)
        try:
            status = client.remote(active, query, 18)
        except (subprocess.TimeoutExpired, ValueError):
            continue
        for line in status.splitlines():
            if line.startswith("REPORT "):
                report = json.loads(zlib.decompress(base64.b64decode(line[7:])))
                transport.save(RESULT, report)
                require("error" not in report, report.get("error"))
                require(report["archive"] == config["archive"], "wrong archive")
                line = f"{len(report['trials'])} completed, {report.get('running','idle')}"
                if report.get("done"):
                    return
            elif not line.startswith("BUILD "):
                continue
            if line != last:
                print(line, flush=True)
                last = line
    require(RESULT.is_file(), "time limit before first result")


def run(archive):
    client = transport.Colab(NAME, "T4")
    transport.RATE_CEILING = RATE
    if LEDGER.exists():
        prior = json.loads(LEDGER.read_bytes())
        if prior["active"]:
            transport.release(client, prior, LEDGER)
        print("Allocation closed")
        return
    require(not RESULT.exists(), "prior result already recorded")
    meter = client.meter()
    require(transport.idle(meter) and meter["balance"] > 1, "Colab busy or low balance")
    start = time.time()
    active = dict(notebook=str(uuid.uuid4()), started=start, deadline=start+DURATION,
                  initial_meter=meter, gpu="T4", archive=digest(archive), runner=digest(HERE/"remote.py"))
    ledger = dict(active=active, initial_balance=meter["balance"], elapsed_estimate=0, metered=0, history=[])
    transport.save(LEDGER, ledger)
    try:
        os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "105"
        try:
            active["endpoint"] = client.create(active)
        finally:
            os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "9"
        transport.save(LEDGER, ledger)
        current = client.meter()
        active["peak_rate"] = current["rate"]
        transport.save(LEDGER, ledger)
        require(current["count"] == 1 and current["endpoints"] == [active["endpoint"]]
                and 0 < current["rate"] <= RATE, "unexpected assignment or rate")
        client.arm(active, *HARDWARE["T4"])
        print("T4 armed", current["rate"], flush=True)
        measure(client, active, archive)
    finally:
        transport.release(client, ledger, LEDGER)
        print("Released", ledger["history"][-1]["release_meter"], ledger["elapsed_estimate"], flush=True)


if __name__ == "__main__":
    os.umask(0o077)
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp)/"source.tar.gz"
        package(archive)
        print("Source bytes", archive.stat().st_size, flush=True)
        if sys.argv[1:] == ["--run"]:
            with (HERE/"pilot.lock").open("a+") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                run(archive)
        elif sys.argv[1:] == ["--check"]:
            with tarfile.open(archive) as tar:
                tar.extractall(path=tmp, filter="data")
            subprocess.run(["nice", "-n", "18", "clang++", "-std=c++20", "-DMETAL_BACKEND",
                            "-Isrc/metal", "-fsyntax-only", "src/main.cpp"], cwd=tmp, check=True)
