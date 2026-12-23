"""One GPU worker and one GMP worker. Times share the host's monotonic clock."""
import base64
from concurrent.futures import ThreadPoolExecutor
import ctypes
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
        raise ValueError(message)


def export(path, p):
    raw = path.read_bytes()
    require(len(raw) == (p+7)//8 and raw[0] < 1 << (p%8), "register width")
    chunk = 4 << 20
    hashes = []
    for i, start in enumerate(range(0,len(raw),chunk)):
        piece = raw[start:start+chunk]
        Path(f"{p}-{path.stem}-{i}.bin").write_bytes(piece)
        hashes.append(sha256(piece).hexdigest())
    return dict(sha256=sha256(raw).hexdigest(),low64=raw[-8:].hex(),pieces=hashes)


def gcd_job(p, path):
    from factor import controls, gcd
    lib = controls()
    raw = path.read_bytes()
    require(len(raw) == (p+7)//8 and 0 < int.from_bytes(raw,"big") < (1<<p)-1, "invalid product")
    start = time.monotonic()
    cpu_start = time.thread_time()
    f = gcd(lib,raw,p)
    elapsed_cpu = time.thread_time()-cpu_start
    end = time.monotonic()
    require(0 < f and f.bit_length() < p, "invalid gcd")
    if f > 1:
        require(pow(2,p,f) == 1 and int.from_bytes(raw,"big")%f == 0, "invalid divisor")
    return dict(p=p, factor=hex(f), start=start, end=end, cpu=elapsed_cpu, acc=sha256(raw).hexdigest(),
                gmp=ctypes.c_char_p.in_dll(lib,"__gmp_version").value.decode())


def control(program,stop):
    folder = Path("control")
    folder.mkdir()
    start = time.monotonic()
    proc = subprocess.run([program,"--control"],cwd=folder,stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT,text=True,timeout=min(90,stop-time.time()))
    require(proc.returncode == 0,proc.stdout[-1800:])
    value = sha256((folder/"control.bin").read_bytes()).hexdigest()
    require(value == "2c79407ef66e7fff139c78950dd9645549c9d48407f12605e6b95399c9cecdab",
            "sparse accumulator control failed")
    return dict(hash=value,log=proc.stdout,elapsed=time.monotonic()-start)


def gpu_job(program,seed,report,stop,update):
    from build_worker import digest
    p = seed["p"]
    folder = Path(str(p))
    folder.mkdir()
    path = folder/"gpu.log"
    row = dict(p=p,start=time.monotonic())
    with path.open("wb") as log:
        with subprocess.Popen([program,str(p)],cwd=folder,stdout=log,stderr=subprocess.STDOUT) as job:
            try:
                while job.poll() is None:
                    require(time.time()<stop,"GPU cutoff")
                    if "prefixes" not in row and (folder/"prefix-30.bin").exists():
                        require((folder/"exponent.le").read_bytes()==Path(f"{p}.le").read_bytes(),
                                "unexpected exponent")
                        row["power_sha256"] = digest(folder/"exponent.le")
                        row["prefixes"] = [digest(folder/f"prefix-{k}.bin") for k in range(27,31)]
                        require(row["prefixes"] == [h["sha256_be"] for h in seed["checks"]],"bad prefix")
                    report["progress"] = path.read_text(errors="replace")[-640:]
                    stage = 2 if (folder/"x.bin").exists() else 1
                    update(f"{p} stage {stage}")
                    time.sleep(1)
            finally:
                if job.poll() is None:
                    job.kill()
    row["end"] = time.monotonic()
    row["log"] = path.read_text(errors="replace")
    require(job.returncode==0 and "prefixes" in row,row["log"][-1700:])
    report.pop("progress",None)
    row["items"] = base64.b64encode(zlib.compress((folder/"items.txt").read_bytes())).decode()
    return row


def run(report):
    config = json.loads(Path("config.json").read_bytes())
    require(sha256(Path("source.tar.gz").read_bytes()).hexdigest()==config["archive"],"source checksum")
    with tarfile.open("source.tar.gz") as tar:
        tar.extract("build_worker.py",filter="data")
    from build_worker import run as build, publish
    require(not config["plans"],"build only")
    build(report)
    from factor import controls
    controls()
    stop = config["cutoff"]-18
    program = Path("build-cuda/prpll").resolve()
    seeds = json.loads(Path("seed.json").read_bytes())
    require([s["p"] for s in seeds]==[340124137,340125937],"unexpected targets")
    report["running"] = "sparse control"
    publish(report)
    report["control"] = control(program,stop)
    pending = []
    report["gcd"] = []

    def update(label):
        while pending and pending[0].done():
            report["gcd"].append(pending.pop(0).result())
        report["running"] = f"{label}, {len(pending)} GCD outstanding"
        publish(report)

    with ThreadPoolExecutor(max_workers=1) as cpu:
        for seed in seeds:
            row = gpu_job(program,seed,report,stop,update)
            p = seed["p"]
            folder = Path(str(p))
            pending.append(cpu.submit(gcd_job,p,folder/"acc.bin"))
            row["files"] = {name:export(folder/(name+".bin"),p) for name in ("acc","x")}
            report["trials"].append(row)
            update(f"{p} checked")
        while pending:
            require(time.time()<stop,"GCD cutoff")
            update("final checks")
            if pending:
                time.sleep(2)
    for row,g in zip(report["trials"],report["gcd"],strict=True):
        require(g["p"]==row["p"] and g["acc"]==row["files"]["acc"]["sha256"],"wrong GCD")
    report.pop("running")


if __name__=="__main__":
    report = {}
    try:
        run(report)
    except Exception:
        report["error"] = traceback.format_exc()[-2400:]
        if Path("build.log").exists():
            report["error"] += Path("build.log").read_text(errors="replace")[-850:]
    report["done"] = True
    Path("pending").write_text(json.dumps(report))
    Path("pending").replace("report.json")
