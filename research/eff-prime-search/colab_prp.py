"""Bounded Colab continuation of the Mac base-3 PRP with two integer NTT controls."""
import argparse
import base64
import fcntl
import hashlib
import json
import os
from pathlib import Path
import signal
import sys
import tempfile
import time
import uuid

import colab_tf_band as transport
from colab_tf_band_evidence import ROOT, require


EXP = 332268407
ANCHOR = 8695
CONTROL = 9271
TARGET = CONTROL + 98304
NTT_REPORT = "3e34c56b80f1dd14f3a526d9ff33ddd00c5b9fc52e54ed4872fffcaad567777e"
WORK = ROOT / f"short-transform-{EXP}"
OUTPUT = ROOT / f"colab-prp-{EXP}"
NAME = f"eff-prp-{EXP}"
BUDGET = 1.6
HARDWARE = {"A100": (transport.GPU, "8.0"), "L4": ("NVIDIA L4", "8.9"), "T4": ("Tesla T4", "7.5")}
CHECKPOINT = "2f0e268315ebba4cd94b7c5e3c66cc9b8c1bd94fce4fabb18b31956c2186ef17"


def digest(file):
    with file.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def inputs():
    native = ROOT / f"prp-{EXP}" / f"m_{EXP}.ckpt"
    require(digest(native) == CHECKPOINT, "the native checkpoint changed")
    refs = {"x-55.bin": "223a6a46ef4db71b074da924e68233ba83ef7d4db25adca19a33a17cf72de9d9"}
    for step in (4279, 4599, ANCHOR):
        for key, prefix in [("x", ""), ("d", "product-")]:
            refs[f"{key}-{step}.bin"] = digest(WORK / f"prp-verified-{prefix}{step}.bin")
    require(refs["x-8695.bin"] == "cb3151cf968ae9813741103c1cdc09456abc93ba3c0f8aa8a50c7c883761fcf7"
            and refs["d-8695.bin"] == "efeb70e7183f2b95ed679342152e4ce70442e354bc613f34ba5aebaeda50bfd0",
            "the verified register pair changed")
    ntt_path = OUTPUT / "ntt-final.json"
    require(digest(ntt_path) == NTT_REPORT, "the integer transform control changed")
    ntt = json.loads(ntt_path.read_bytes())
    require(ntt["cuFFT"] == refs and ntt["anchor"] == ANCHOR and ntt["target"] == CONTROL - 64,
            "the prior GPU run and native references disagree")
    for key, prefix in [("x", ""), ("d", "product-")]:
        filename = f"{key}-{CONTROL - 64}.bin"
        require(ntt["hashes"][f"{key}-{ANCHOR}.bin"] == refs[f"{key}-{ANCHOR}.bin"]
                and ntt["hashes"][filename] == digest(WORK / f"segment-{prefix}{CONTROL-64}.bin"),
                "integer transform checkpoint changed")
        refs[filename] = ntt["hashes"][filename]
        refs[f"{key}-{CONTROL}.bin"] = ntt["hashes"][f"{key}-{CONTROL}.bin"]
    return dict(exponent=EXP, target=TARGET, references=refs, start=ANCHOR,
                source_sha256=digest(Path(__file__).with_suffix(".cu")))


def contents(client, active):
    from colab_cli.contents import ContentsClient
    session = client.state.get_session(NAME)
    require(session.endpoint == active["endpoint"], "session identity changed")
    return ContentsClient(session), "content/eff-mfaktc-band-" + active["notebook"]


def send_inputs(client, active):
    files, folder = contents(client, active)
    with tempfile.TemporaryDirectory() as temp:
        piece = Path(temp) / "chunk"
        for key, prefix in (("x", ""), ("d", "product-")):
            with (WORK / f"prp-verified-{prefix}{ANCHOR}.bin").open("rb") as source:
                for index in range(8):
                    require(time.time() + 310 < active["deadline"] - transport.RELEASE_RESERVE,
                            "insufficient lease for checkpoint restoration")
                    piece.write_bytes(source.read(5 << 20))
                    files.upload(str(piece), f"{folder}/{key}-{ANCHOR}.{index}")
                require(not source.read(1), "invalid checkpoint length")


def remote_start(client, active, config):
    deadline = active["deadline"] - transport.RELEASE_RESERVE
    code = client.prefix(active) + f"""
os.kill(int((folder / "armed").read_text()), 0)
assert time.time()+290 < {deadline!r}
(folder / "lease.tmp").write_text(str(min({deadline!r}, time.time()+105)))
(folder / "lease.tmp").replace(folder / "lease")
(folder / "colab_prp.cu").write_bytes(base64.b64decode({transport.payload_text("colab_prp.cu")!r}))
(folder / "run.py").write_bytes(base64.b64decode({transport.payload_text("colab_prp_remote.py")!r}))
(folder / "input.json").write_text({json.dumps(config)!r})
with (folder / "native.log").open("wb") as log:
    prp_proc = subprocess.Popen([sys.executable, "-u", "run.py"], cwd=folder, stdin=subprocess.DEVNULL,
                                stdout=log, stderr=subprocess.STDOUT, start_new_session=True, close_fds=True)
print("PRP_STARTED", flush=True)
"""
    require("PRP_STARTED" in client.remote(active, code, 36), "CUDA start unconfirmed")


def observe(client, active):
    deadline = active["deadline"] - transport.RELEASE_RESERVE
    code = client.prefix(active) + f"""
os.kill(int((folder / "armed").read_text()), 0)
(folder / "lease.tmp").write_text(str(min({deadline!r}, time.time()+125)))
(folder / "lease.tmp").replace(folder / "lease")
log = (folder / "native.log").read_text(errors="replace")
report = folder / "report.json"
if report.is_file():
    print("RESULT " + report.read_text(), flush=True)
elif (folder / "failed").exists() or prp_proc.poll() is not None:
    print("FAILED " + json.dumps(log[-1800:]), flush=True)
else:
    print("PROGRESS " + json.dumps(log.strip().splitlines()[-1:]), flush=True)
"""
    while time.time() + 80 < deadline:
        time.sleep(12)
        output = client.remote(active, code, 25)
        for line in output.splitlines():
            if line.startswith("FAILED "):
                raise RuntimeError(json.loads(line[7:]))
            if line.startswith("PROGRESS "):
                print("CUDA", json.loads(line[9:]), flush=True)
            if line.startswith("RESULT "):
                return json.loads(line[7:])
    raise TimeoutError("remaining runtime reserved for transfer and release")


def validate(report, config):
    end = report["target"]
    refs = {f"{key}-{step}.bin": config["references"][f"{key}-{step}.bin"]
            for key in ("x", "d") for step in (ANCHOR, CONTROL - 64, CONTROL)}
    require(report["references"] == refs and report["source_sha256"] == config["source_sha256"],
            "reference comparisons or build differ")
    require(report["restored_step"] == ANCHOR and CONTROL < end <= TARGET and (end - CONTROL) % 2048 == 0,
            "unexpected restart or stop point")
    expected = [CONTROL - 64, CONTROL, *range(CONTROL + 2048, end + 1, 2048), end + 64]
    require([row[0] for row in report["checks"]] == expected, "missing Gerbicz-Li check")
    prior = 0
    for step, error, seconds in report["checks"]:
        require(0 <= error < 0.32 and prior < seconds < 400, f"unexpected timing or error at {step}")
        prior = seconds
    names = {f"{role}-{step}.bin" for role in ("x", "d") for step in (end, end + 64)}
    require(len(report["pieces"]) == 14 and set(report["hashes"]) == names, "incomplete register transfer plan")
    for value in [*report["pieces"], *report["hashes"].values()]:
        require(len(value) == 64 and bytes.fromhex(value).hex() == value, "invalid transfer digest")


def receive(client, active, report, directory):
    files, folder = contents(client, active)
    last = report["target"]
    for role, prefix, first in [("x", "", 0), ("d", "product-", 7)]:
        result = directory / f"segment-{prefix}{last}.bin"
        if result.exists() and digest(result) == report["hashes"][f"{role}-{last}.bin"]:
            continue
        pending = result.with_suffix(".pending")
        with pending.open("wb") as out:
            for i in range(first, first + 7):
                local = directory / "chunk.tmp"
                for attempt in range(3):
                    require(time.time() + 12 < active["deadline"] - transport.RELEASE_RESERVE,
                            "transfer window expired")
                    try:
                        files.download(f"{folder}/part-{i:02d}.bin", str(local))
                        require(digest(local) == report["pieces"][i], "chunk checksum mismatch")
                        break
                    except Exception as error:
                        print(f"transfer retry for piece {i}: {type(error).__name__}", flush=True)
                else:
                    raise RuntimeError(f"unable to retrieve piece {i}")
                out.write(local.read_bytes())
                local.unlink()
            out.flush()
            os.fsync(out.fileno())
        require(pending.stat().st_size == 41533551 and digest(pending) == report["hashes"][f"{role}-{last}.bin"],
                "full residue failed transfer validation")
        pending.replace(result)
        print("Verified", result.name, digest(result), flush=True)


def integer_comparison(client, active, report):
    """Replay the final block with the exact transform used for the restart controls."""
    cutoff = active["deadline"] - transport.RELEASE_RESERVE
    require(time.time() + 75 < cutoff, "insufficient time for integer comparison")
    archive = OUTPUT / "ntt-input.tar.gz"
    source = json.loads((OUTPUT / "ntt-final.json").read_bytes())["source_sha256"]
    require(digest(archive) == source, "the integer transform source changed")
    end = report["target"]
    code = client.prefix(active) + f"""
import hashlib, io, tarfile
os.kill(int((folder / "armed").read_text()), 0)
(folder / "lease.tmp").write_text(str(min({cutoff!r}, time.time()+78)))
(folder / "lease.tmp").replace(folder / "lease")
payload = base64.b64decode({base64.b64encode(archive.read_bytes()).decode()!r})
assert hashlib.sha256(payload).hexdigest() == {source!r}
meta = folder / "ntt"
meta.mkdir()
with tarfile.open(fileobj=io.BytesIO(payload), mode="r:gz") as archive:
    archive.extractall(meta, filter="data")
with (meta / "build.log").open("wb") as log:
    subprocess.run(["apt-get", "download", "libgmp-dev", "libgmpxx4ldbl"], cwd=meta,
                   stdout=log, stderr=log, check=True, timeout=10)
    for deb in meta.glob("*.deb"):
        subprocess.run(["dpkg-deb", "-x", str(deb), "."], cwd=meta, check=True)
    subprocess.run(["g++", "-std=c++20", "-O3", "-DGPU", "-I.", "-Iscaled", "-Ibalanced/include",
                    "-Ibalanced/include/marin", "-Iusr/include", "-Iusr/include/x86_64-linux-gnu",
                    "scaled/probe.cpp", "usr/lib/x86_64-linux-gnu/libgmpxx.a",
                    "usr/lib/x86_64-linux-gnu/libgmp.a", "-lOpenCL", "-o", "advance"],
                   cwd=meta, stdout=log, stderr=log, check=True, timeout=25)
for role, prefix in [("x", ""), ("d", "product-")]:
    os.link(folder / f"{{role}}-{end}.bin", meta / f"segment-{{prefix}}{end}.bin")
run = subprocess.run([str(meta / "advance"), str(meta), "advance", "portable", "{end}", "1"],
                     cwd=meta, capture_output=True, text=True, check=True, timeout=43)
hashes = {{}}
for role, prefix in [("x", ""), ("d", "product-")]:
    for step in ({end}, {end+64}):
        path = meta / f"segment-{{prefix}}{{step}}.bin"
        assert path.stat().st_size == {((EXP+7)//8)}
        hashes[f"{{role}}-{{step}}.bin"] = hashlib.sha256(path.read_bytes()).hexdigest()
print("INTEGER " + json.dumps(dict(hashes=hashes, log=run.stdout, source_sha256={source!r})))
"""
    result = client.remote(active, code, 60)
    records = [json.loads(line[8:]) for line in result.splitlines() if line.startswith("INTEGER ")]
    require(len(records) == 1, "missing exact integer continuation")
    record = records[0]
    transport.save(OUTPUT / "integer-check.json", record)
    require(record["hashes"] == report["hashes"] and record["source_sha256"] == source,
            "the CUDA and integer transform registers disagree")
    require(record["log"].splitlines()[-4:] == ["PASS restored residue", "PASS restored Gerbicz product",
            "PASS cumulative base-3 Gerbicz identity", f"PASS checked segment {end}..{end+64}"],
            "the integer continuation was incomplete")
    print("Exact integer continuation matched both registers at", end + 64, flush=True)


def main(gpu):
    OUTPUT.mkdir(mode=0o700, exist_ok=True)
    budget = OUTPUT / "budget.json"
    ledger = json.loads(budget.read_text()) if budget.exists() else None
    if ledger and ledger["active"]:
        transport.release(transport.Colab(NAME, ledger["active"].get("gpu", "A100")), ledger, budget)
    client = transport.Colab(NAME, gpu)
    if (OUTPUT / "verified-transfer.json").exists():
        raise SystemExit("the one-time continuation already returned")
    config = inputs()
    meter = client.meter()
    require(transport.idle(meter) and meter["balance"] >= BUDGET, "Colab account in use or balance low")
    if not ledger:
        ledger = dict(initial_balance=meter["balance"], metered=0, elapsed_estimate=0, active=None, history=[])
    # Failed provisioning with no assigned endpoint is recorded separately
    # from actual GPU time. Always include any balance delta in the budget.
    reserved = sum((record["released"] - record["started"]) * record.get("peak_rate", 9.60) / 3600
                   for record in ledger["history"] if record.get("endpoint"))
    left = BUDGET - max(ledger["metered"], reserved, ledger["initial_balance"] - meter["balance"])
    require(left > 0.5, "insufficient time for another GPU lease within this budget")
    started = time.time()
    active = dict(notebook=str(uuid.uuid4()), started=started, initial_meter=meter, gpu=gpu,
                  deadline=started + left * 3600 / transport.RATE_CEILING)
    ledger["active"] = active
    transport.save(budget, ledger)
    try:
        # GPU provisioning can take longer than an ordinary metering call.
        os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "165"
        try:
            active["endpoint"] = client.create(active)
        except Exception as error:
            active["allocation_failure"] = type(error).__name__
            active["method"] = getattr(getattr(error, "request", None), "method", None)
            transport.save(budget, ledger)
            print("Colab provisioning:", active["method"], active["allocation_failure"], flush=True)
            raise
        finally:
            os.environ["COLAB_CLI_REQUEST_TIMEOUT"] = "9"
        transport.save(budget, ledger)
        current = client.meter()
        active["peak_rate"] = current["rate"]
        transport.save(budget, ledger)
        require(current["count"] == 1 and current["endpoints"] == [active["endpoint"]]
                and 0 < current["rate"] <= transport.RATE_CEILING, "unexpected assignment or price")
        active["deadline"] = min(time.time() + 660, started + left * 3600 / current["rate"])
        config["hardware"], config["capability"] = HARDWARE[gpu]
        transport.save(budget, ledger)
        print(gpu, "allocated at", current["rate"], "CU/hr", flush=True)
        client.arm(active, *HARDWARE[gpu])
        send_inputs(client, active)
        remote_start(client, active, config)
        report = observe(client, active)
        validate(report, config)
        transport.save(OUTPUT / "remote.json", report)
        print("Checked through", report["target"], "retrieving both registers", flush=True)
        receive(client, active, report, OUTPUT)
        if gpu == "T4" and time.time() + 75 < active["deadline"] - transport.RELEASE_RESERVE:
            print("Checking the last 64 steps with the integer transform", flush=True)
            integer_comparison(client, active, report)
        transport.save(OUTPUT / "verified-transfer.json", dict(report, exponent=EXP, seed=3, gpu=gpu,
                       predecessor_sha256=CHECKPOINT, predecessor_verified=ANCHOR))
    finally:
        transport.release(client, ledger, budget)
        print("Colab released. Balance", ledger["history"][-1]["release_meter"]["balance"],
              "metered CU", ledger["metered"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gpu", choices=HARDWARE, default="A100")
    args = parser.parse_args()
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    with (ROOT / f"prp-{EXP}" / "worker.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main(args.gpu)
