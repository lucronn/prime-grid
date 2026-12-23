"""Single T4 P-1 run with a short, independent full-width control."""
import base64
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import time
import traceback
import zlib


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def split(name, size):
    raw = Path(f"job/{name}.bin").read_bytes()
    require(len(raw) == size, "unexpected register width")
    hashes = []
    chunk = 4 << 20
    for start in range(0, size, chunk):
        piece = raw[start:start+chunk]
        Path(f"{name}-{len(hashes)}.bin").write_bytes(piece)
        hashes.append(sha256(piece).hexdigest())
    return dict(sha256=sha256(raw).hexdigest(), pieces=hashes, low64=raw[-8:].hex())


def run(report):
    config = json.loads(Path("config.json").read_bytes())
    require(sha256(Path("source.tar.gz").read_bytes()).hexdigest() == config["archive"], "wrong source")
    with tarfile.open("source.tar.gz") as tar:
        tar.extract("build_worker.py", filter="data")
    from build_worker import run as build, publish, digest
    require(not config["plans"], "expected build only")
    build(report)
    from factor import controls
    controls()
    program = Path("build-cuda/prpll").resolve()
    stop = config["cutoff"]-20
    seed = json.loads(Path("seed.json").read_bytes())
    report["running"] = "full-width control"
    publish(report)
    control = Path("control")
    control.mkdir()
    begin = time.monotonic()
    proc = subprocess.run([program, "--control"], cwd=control, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=min(100, stop-time.time()))
    require(proc.returncode == 0, proc.stdout[-1700:])
    expected = "2c79407ef66e7fff139c78950dd9645549c9d48407f12605e6b95399c9cecdab"
    require(digest(control/"control.bin") == expected, "stage two control digest failed")
    report["trials"].append(dict(log=proc.stdout, control=expected, elapsed=time.monotonic()-begin))
    job = Path("job")
    job.mkdir()
    report["running"] = "stage one"
    publish(report)
    begin = time.monotonic()
    with (job/"gpu.log").open("wb") as log:
        with subprocess.Popen([program], cwd=job, stdout=log, stderr=subprocess.STDOUT) as worker:
            try:
                while worker.poll() is None:
                    require(time.time() < stop, "GPU cutoff")
                    if (job/"prefix-29.bin").exists() and "prefixes" not in report:
                        require((job/"exponent.le").read_bytes() == Path("expected.le").read_bytes(),
                                "wrong stage-one exponent")
                        report["power_sha256"] = digest("expected.le")
                        prefixes = [digest(job/f"prefix-{i}.bin") for i in (27,28,29)]
                        require(prefixes == [r["sha256_be"] for r in seed["checks"]], "bad prefix")
                        report["prefixes"] = prefixes
                    report["running"] = "stage two" if (job/"x.bin").exists() else "stage one"
                    report["progress"] = (job/"gpu.log").read_text(errors="replace")[-680:]
                    publish(report)
                    time.sleep(2)
            finally:
                if worker.poll() is None:
                    worker.kill()
    transcript = (job/"gpu.log").read_text(errors="replace")
    require(worker.returncode == 0 and "prefixes" in report, transcript[-1800:])
    report["trials"].append(dict(log=transcript, elapsed=time.monotonic()-begin))
    report.pop("progress", None)
    report.pop("running")
    # x=1 modulo any stage-one factor, so it also divides every stage-two difference.
    # Compute the single GCD while the controller retrieves both registers.
    subprocess.Popen([sys.executable, "factor.py"], stdin=subprocess.DEVNULL,
                     start_new_session=True, close_fds=True)
    report["files"] = {name:split(name, seed["bytes_per_residue"]) for name in ("acc","x")}
    report["items"] = base64.b64encode(zlib.compress((job/"items.txt").read_bytes())).decode()


if __name__ == "__main__":
    report = {}
    try:
        run(report)
    except Exception:
        report["error"] = traceback.format_exc()[-2200:]
        if Path("build.log").exists():
            report["error"] += Path("build.log").read_text(errors="replace")[-850:]
    report["done"] = True
    Path("pending").write_text(json.dumps(report))
    Path("pending").replace("report.json")
