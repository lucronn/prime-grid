"""Run each checked PRPLL plan from 3 with isolated JIT caches."""
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import time
import traceback


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def publish(report):
    Path("pending").write_text(json.dumps(report))
    Path("pending").replace("report.json")


def trial(program, i, p, plan, stop):
    folder = Path(f"trial-{i}")
    folder.mkdir()
    start = time.monotonic()
    proc = subprocess.run([program, str(p), plan], cwd=folder, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=min(85, stop-time.time()), text=True)
    if proc.returncode:
        raise ValueError(proc.stdout[-1250:])
    phase = p % 64
    hashes = {}
    for step in (27, 28, phase, phase+128, phase+2048, phase+4096):
        row = hashes[str(step)] = {}
        for key, tag in (("x", ""), ("d", "product-")):
            if step < phase and key == "d":
                continue
            path = folder / f"segment-{tag}{step}.bin"
            if path.stat().st_size != (p+7)//8:
                raise ValueError("unexpected register length")
            row[key] = digest(path)
    return dict(hashes=hashes, log=proc.stdout, elapsed=time.monotonic()-start)


def run(report):
    config = json.loads(Path("config.json").read_bytes())
    stop = config["cutoff"]-16
    if digest("source.tar.gz") != config["archive"]:
        raise ValueError("source checksum failed")
    with tarfile.open("source.tar.gz") as tar:
        tar.extractall(filter="data")
    if Path("revision").read_text() != "1f58cbc624bc8659f01ee556398bf164f32a500d":
        raise ValueError("unexpected PRPLL revision")
    compiler = next(c for c in ("g++-13", "g++-12", "g++-11", "g++") if shutil.which(c))
    flags = "-O1 -std=c++20 -DNDEBUG -DCUDA_BACKEND -Isrc/cuda -I/usr/local/cuda/include"
    command = ["make", "-s", "-j2", "CUDA=1", "CXX="+compiler, "CXXFLAGS="+flags,
               "VERSION=1f58cbc624", "LDFLAGS=-L/usr/local/cuda/lib64/stubs"]
    start = time.monotonic()
    with Path("build.log").open("wb") as log:
        subprocess.run(command, timeout=min(190, stop-time.time()-110),
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    program = Path("build-cuda/prpll").resolve()
    report.update(binary=digest(program), compiler=compiler, archive=config["archive"],
                  build_seconds=time.monotonic()-start, trials=[])
    for i, (p, plan) in enumerate(config["plans"]):
        if time.time()+52 > stop:
            break
        report["running"] = plan + " at " + str(p)
        publish(report)
        row = dict(exponent=p, plan=plan)
        try:
            row.update(trial(program, i, p, plan, stop))
        except Exception:
            row["error"] = traceback.format_exc()[-1400:]
        report["trials"].append(row)
        report.pop("running")
        publish(report)


if __name__ == "__main__":
    report = {}
    try:
        run(report)
    except Exception:
        report["error"] = traceback.format_exc()[-1000:]
        if Path("build.log").exists():
            report["error"] += Path("build.log").read_text(errors="replace")[-1800:]
    report["done"] = True
    publish(report)
