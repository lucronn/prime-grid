"""Compare CUDA workers against checked CPU and Mac GPU checkpoints."""
import fcntl
import json
import os
from pathlib import Path
import signal
import statistics
import sys
import tarfile
import tempfile
import time
import uuid

from colab_cli.contents import ContentsClient
import colab_tf_band as transport
from colab_prp import HARDWARE, WORK, digest, require


RACE = WORK / "race"
PAIRED = sys.argv[1:] == ["--paired"]
TUNE = sys.argv[1:] in (["--tune"], ["--prepare-tune"])
RUN = RACE / ("cuda-tune" if TUNE else "cuda-paired" if PAIRED else "cuda-replay")
LEDGER = RUN / "budget.json"
NAME = "eff-prpll-332268407-replay"
RATE = 1.32
TOTAL_SECONDS = 540 if TUNE else 750


def package(path):
    src = RACE / "checked-prpll"
    if digest(src / "src/main.cpp") != digest(RACE / "checked-prpll.cpp"):
        raise ValueError("build current checked-prpll.cpp first")
    with tarfile.open(path, mode="w:gz") as archive:
        for name in ("Makefile", "genbundle.sh", "revision", "LICENSE"):
            archive.add(src / name, arcname=name)
        if PAIRED:
            archive.add(Path(__file__).with_name("colab_prp.cu"), arcname="colab_prp.cu")
        if TUNE:
            from colab_prpll_tune import add_workers
            add_workers(archive, RACE)
        for file in sorted((src / "src").rglob("*")):
            if TUNE and file == src / "src/main.cpp":
                continue
            if file.is_file() and file.name not in ("bundle.cpp", "version.inc") and not file.name.startswith("."):
                archive.add(file, arcname=file.relative_to(src))
    require(path.stat().st_size < 5 << 20, "unexpected archive size")


def replay(client, active, archive, inputs, references):
    session = client.state.get_session(NAME)
    require(session.endpoint == active["endpoint"], "Colab assignment changed")
    api = ContentsClient(session)
    folder = "content/eff-mfaktc-band-" + active["notebook"]
    cutoff = active["deadline"] - transport.RELEASE_RESERVE
    prefix = client.prefix(active) + f"""
os.kill(int((folder / "armed").read_text()), 0)
(folder / "lease.tmp").write_text(str(min({cutoff!r}, time.time()+130)))
(folder / "lease.tmp").replace(folder / "lease")
"""
    api.upload(str(archive), folder + "/source.tar.gz")
    setup = prefix + f"""
runner = folder / "run.py"
runner.write_bytes(base64.b64decode({transport.payload_text("colab_prpll_remote.py")!r}))
(folder / "config.json").write_text(json.dumps({dict(archive=digest(archive), inputs=inputs, cutoff=cutoff, paired=PAIRED, tune=TUNE)!r}))
with (folder / "driver.log").open("wb") as log:
    proc = subprocess.Popen([sys.executable, str(runner)], cwd=folder, stdin=subprocess.DEVNULL,
                            stdout=log, stderr=log, start_new_session=True, close_fds=True)
print("BUILD_STARTED", proc.pid)
"""
    require("BUILD_STARTED" in client.remote(active, setup, 32), "could not start build")
    print("Building CUDA, uploading two input registers", flush=True)
    status = prefix + """
report = folder / "report.json"
if report.exists():
    print("DONE " + report.read_text())
elif (folder / "progress").exists():
    print("BUILD", (folder / "progress").read_text())
elif (folder / "baseline.log").exists():
    print("BUILD timing cuFFT")
elif (folder / "replay.log").exists():
    print("BUILD timing PRPLL")
elif (folder / "build.log").exists():
    print("BUILD", len(list((folder / "build-cuda").glob("*.o"))))
"""

    last_status = None

    def query():
        nonlocal last_status
        data = client.remote(active, status, 22)
        for line in data.splitlines():
            if line.startswith("DONE "):
                report = json.loads(line[5:])
                require("error" not in report, report.get("error"))
                return report
            if line.startswith("BUILD ") and line != last_status:
                print(line, flush=True)
                last_status = line
        return None

    piece = archive.parent / "chunk"
    for key, stem in (("x", ""), ("d", "product-")):
        with (WORK / "idle-stream" / f"gmp-{stem}15479.bin").open("rb") as source:
            for i in range(8):
                require(time.time() + 65 < cutoff, "insufficient time left for replay")
                if i % 4 == 0:
                    query()
                piece.write_bytes(source.read(5 << 20))
                api.upload(str(piece), f"{folder}/{key}.{i}")
            require(not source.read(1), "unexpected data after final chunk")
    client.remote(active, prefix + '(folder / "ready").touch()', 22)
    while time.time() + 10 < cutoff:
        report = query()
        if report is not None:
            transport.save(RUN / "report.json", report)
            if TUNE:
                from colab_prpll_tune import verify
                require(report["source"] == digest(archive) and report["inputs"] == inputs,
                        "tuning sources or inputs differ")
                print(verify(report, references), flush=True)
                return
            require(report["hashes"] == references and report["source"] == digest(archive),
                    "reference comparison or source check failed")
            lines = report["log"].splitlines()
            end = 17527 if PAIRED else 15607
            require([s for s in lines if s.startswith("PASS ")] == [
                "PASS restored residue", "PASS restored Gerbicz product",
                "PASS cumulative base-3 Gerbicz identity", f"PASS checked segment 15479..{end}"],
                "incomplete block")
            if PAIRED:
                require(report["baseline_hashes"] == references, "cuFFT diverged from both Mac controls")
                print("PASS matched interval, PRPLL", report["seconds"], "cuFFT", report["baseline_seconds"],
                      "speedup", report["baseline_seconds"]/report["seconds"], flush=True)
                return
            times = [line.split() for line in lines if line.startswith("ARITHMETIC ")]
            require(sum(int(t[2]) for t in times) == 192, "missing measurements")
            rate = statistics.median(float(t[3])/8 for t in times if t[2] == "8")
            print(f"PASS both CPU hashes, T4 median {rate:.5f} ms per square", flush=True)
            return
        time.sleep(10)
    raise TimeoutError("Colab time limit reached")


def main(archive):
    client = transport.Colab(NAME, "T4")
    if LEDGER.exists():
        previous = json.loads(LEDGER.read_bytes())
        if previous["active"]:
            transport.release(client, previous, LEDGER)
        raise SystemExit("One-time T4 allocation already ended")
    inputs = json.loads((WORK / "idle-stream/gmp-control.json").read_text())["checks"]["15479"]["hashes"]
    seconds = TOTAL_SECONDS
    if TUNE:
        from colab_prpll_tune import references_for
        references = references_for(WORK)
    elif PAIRED:
        previous = json.loads((RACE / "cuda-replay/budget.json").read_text())
        require(previous["active"] is None, "prior allocation still active")
        seconds -= sum(h["released"] - h["started"] for h in previous["history"])
        require(seconds > 500, "insufficient time for paired comparison")
        controls = json.loads((RACE / "metal-replay/stream.json").read_text())
        references = controls["metal"]["hashes"]
        require(references == controls["marin"]["hashes"], "Mac results disagree")
    else:
        references = json.loads((WORK / "cpu-dwt/checked-15607/receipt.json").read_text())["hashes"]
    for k, prefix in (("x", ""), ("d", "product-")):
        require(digest(WORK / f"idle-stream/gmp-{prefix}15479.bin") == inputs[k], "input changed")
        if TUNE:
            continue
        reference = (RACE / f"metal-replay/metal-17527/segment-{prefix}17527.bin" if PAIRED else
                     WORK / f"cpu-dwt/checked-15607/end-{k}.bin")
        require(digest(reference) == references[k], "reference changed")
    meter = client.meter()
    require(transport.idle(meter) and meter["balance"] > 1, "Colab in use or low balance")
    started = time.time()
    active = dict(notebook=str(uuid.uuid4()), started=started, deadline=started+seconds,
                  initial_meter=meter, gpu="T4", archive=digest(archive))
    ledger = dict(active=active, initial_balance=meter["balance"], elapsed_estimate=0, metered=0, history=[])
    transport.save(LEDGER, ledger)
    try:
        os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "125"
        try:
            active["endpoint"] = client.create(active)
        finally:
            os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "9"
        transport.save(LEDGER, ledger)
        current = client.meter()
        active["peak_rate"] = current["rate"]
        transport.save(LEDGER, ledger)
        require(current["count"] == 1 and current["endpoints"] == [active["endpoint"]]
                and 0 < current["rate"] <= RATE, "unexpected T4 allocation or rate")
        client.arm(active, *HARDWARE["T4"])
        print("T4 assigned at", current["rate"], "CU/hour", flush=True)
        replay(client, active, archive, inputs, references)
    finally:
        transport.release(client, ledger, LEDGER)
        print("Released", ledger["history"][-1]["release_meter"], flush=True)


if __name__ == "__main__":
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    RUN.mkdir(mode=0o700, exist_ok=True)
    with (RUN / "run.lock").open("a+") as lock, tempfile.TemporaryDirectory() as tmp:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        archive = Path(tmp) / "source.tar.gz"
        package(archive)
        if sys.argv[1:] in (["--run"], ["--tune"]) or PAIRED:
            transport.RATE_CEILING = RATE
            main(archive)
        else:
            print("Packaged bytes", archive.stat().st_size)
