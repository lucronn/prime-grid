"""Screen first, then time the first surviving proof under one T4 lease."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import traceback


def run():
    config=json.loads(Path("config.json").read_bytes())
    stop=config["stop"]-8
    for name,digest in config["sources"].items():
        if sha256(Path(name).read_bytes()).hexdigest()!=digest:
            raise ValueError("input changed: "+name)
    compiler=next(name for name in ("g++-13","g++-12","g++-11","g++") if shutil.which(name))
    start=time.monotonic()
    with Path("build.log").open("wb") as log:
        subprocess.run(["nvcc","-ccbin",compiler,"-std=c++17","-O3","-arch=sm_75",
                        "run.cu","-o","factor"],stdout=log,stderr=log,check=True,
                       timeout=min(45,stop-time.time()))
    compiled=time.monotonic()
    seconds=min(95,int(stop-time.time())-20)
    with Path("results.txt").open("wb") as f:
        subprocess.run(["./factor",str(seconds)],stdout=f,stderr=f,check=True,timeout=seconds+12)
    done=time.monotonic()
    output=Path("results.txt").read_bytes()
    result=dict(sources=config["sources"],build=compiled-start,trial_seconds=done-compiled,
                digest=sha256(output).hexdigest(),factor_binary=sha256(Path("factor").read_bytes()).hexdigest())
    terminal=output.decode().splitlines()[-1].split()
    if terminal[0]=="PASS" and time.time()+78 < stop:
        if len(terminal)!=3 or terminal[-1]!="61":
            raise ValueError("unexpected survivor")
        odd=json.loads(Path("targets.json").read_bytes())[terminal[1]]
        sys.argv[1:]=["--remote",str(stop)]
        import colab_quartet
        if not colab_quartet.SURVIVOR or colab_quartet.TF:
            raise ValueError("wrong executable mode")
        colab_quartet.ODD=odd
        result["proof"]=colab_quartet.remote_run(stop)
        result["proof_binary"]=sha256(Path("quartet").read_bytes()).hexdigest()
    result["seconds"]=time.monotonic()-start
    return result


try:
    report=run()
except Exception:
    report=dict(error=traceback.format_exc()[-1200:])
    if Path("build.log").exists():
        report["build_tail"]=Path("build.log").read_text(errors="replace")[-1800:]
    if Path("test.log").exists():
        report["error"]+="\n"+Path("test.log").read_text(errors="replace")[-600:]
Path("report.tmp").write_text(json.dumps(report))
os.replace("report.tmp","report.json")
