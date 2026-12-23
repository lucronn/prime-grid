"""Colab runner for the two comparisons and the new P-1 search."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import tarfile
import time
import traceback


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def check_fold(row,ref):
    p = row["p"]
    low = row["sha256"]
    require(len(low)==64,"missing full register hash")
    h = ref["carries"][str(p)]
    require(f"FOLD OK 14476 128 113 {h} {row['low64']}" in row["log"],"inconsistent product check")
    sample, = re.findall(r"ROUND ([\d.]+) ([\d.]+)",row["log"])
    require(max(map(float,sample))<=.4,"roundoff")
    return h


def first_only(program,seed,native,ref,stop,report):
    from build_worker import digest,publish
    p = seed["p"]
    folder = Path("native" if native else "replay")
    folder.mkdir()
    args = [program,str(p)]
    if native:
        args.append("--native")
    report["running"] = f"{p} " + ("native" if native else "folded replay")
    publish(report)
    start = time.monotonic()
    with (folder/"gpu.log").open("wb") as log:
        with subprocess.Popen(args,cwd=folder,stdout=log,stderr=subprocess.STDOUT) as proc:
            try:
                while proc.poll() is None:
                    require(time.time()<stop,"comparison timeout")
                    report["progress"] = (folder/"gpu.log").read_text(errors="replace")[-550:]
                    publish(report)
                    time.sleep(2)
            finally:
                if proc.poll() is None:
                    proc.kill()
    elapsed = time.monotonic()-start
    transcript = (folder/"gpu.log").read_text(errors="replace")
    require(proc.returncode==0,transcript[-1400:])
    require((folder/"exponent.le").read_bytes()==Path(f"{p}.le").read_bytes(),"exponent mismatch")
    prefixes = [digest(folder/f"prefix-{k}.bin") for k in range(27,31)]
    require(prefixes==[r["sha256_be"] for r in seed["checks"]],"prefix mismatch")
    x = (folder/"x.bin").read_bytes()
    require(len(x)==seed["bytes_per_residue"],"register width")
    row = dict(p=p,elapsed=elapsed,prefixes=prefixes,log=transcript,sha256=sha256(x).hexdigest(),
               power_sha256=digest(folder/"exponent.le"),low64=x[-8:].hex())
    if native:
        checks = re.findall(r" OK\s+(\d+) ([0-9a-f]{16}) ",transcript)
        require(len(checks)==23 and checks[-1]==("14476",row["low64"]),"missing native check")
    else:
        check_fold(row,ref)
        count = (len(x)+(4<<20)-1)//(4<<20)
        archived = b"".join(Path(f"input-{i}.bin").read_bytes() for i in range(count))
        require(sha256(archived).hexdigest()==ref["hash"] and archived==x,"archived result mismatch")
        row["matched_bytes"] = len(x)
    report.pop("progress",None)
    return row


def run(report):
    config = json.loads(Path("config.json").read_bytes())
    require(sha256(Path("source.tar.gz").read_bytes()).hexdigest()==config["archive"],"source mismatch")
    with tarfile.open("source.tar.gz") as tar:
        tar.extract("build_worker.py",filter="data")
    from build_worker import run as build,publish
    require(not config["plans"],"build only")
    build(report)
    from pair_worker import control,export,gpu_job,gcd_job
    from factor import controls
    controls()
    stop = config["cutoff"]-16
    program = Path("build-cuda/prpll").resolve()
    ref = json.loads(Path("seed.json").read_bytes())
    old,fresh = ref["seeds"]
    p = fresh["p"]
    require((old["p"],p)==(340124137,340127537),"unexpected targets")

    def update(label):
        report["running"] = label
        publish(report)

    update("full-width sparse control")
    report["control"] = control(program,stop)
    report["replay"] = first_only(program,old,False,ref,stop,report)
    report["native"] = first_only(program,fresh,True,ref,stop,report)
    row = gpu_job(program,fresh,report,stop,update)
    folder = Path(str(p))
    x = (folder/"x.bin").read_bytes()
    require(x==(Path("native")/"x.bin").read_bytes() and f"MATCH NATIVE {len(x)}" in row["log"],
            "native and folded results differ")
    row.update(sha256=sha256(x).hexdigest(),low64=x[-8:].hex(),matched_bytes=len(x))
    check_fold(row,ref)
    row["files"] = {name:export(folder/(name+".bin"),p) for name in ("x","acc")}
    report["trials"].append(row)
    update("GMP GCD")
    g = gcd_job(p,folder/"acc.bin")
    require(g["acc"]==row["files"]["acc"]["sha256"],"GCD register mismatch")
    report["gcd"] = [g]
    report.pop("running")


if __name__=="__main__":
    report = {}
    try:
        run(report)
    except Exception:
        report["error"] = traceback.format_exc()[-2200:]
        if Path("build.log").is_file():
            report["error"] += Path("build.log").read_text(errors="replace")[-1100:]
    report["done"] = True
    Path("pending").write_text(json.dumps(report))
    Path("pending").replace("report.json")
