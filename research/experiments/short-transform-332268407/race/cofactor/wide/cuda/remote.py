"""Build one self-contained T4 executable and save progress after each slice."""
from hashlib import sha256
import json
from pathlib import Path
import os
import subprocess
import time
import traceback


def main():
    config=json.loads(Path("config.json").read_bytes())
    stop=config["stop"]-8
    for name,expected in config["sources"].items():
        if sha256(Path(name).read_bytes()).hexdigest()!=expected:
            raise ValueError("changed source file: "+name)
    with Path("build.log").open("wb") as stream:
        start=time.monotonic()
        subprocess.run(["nvcc","-std=c++17","-arch=sm_75","-O3","run.cu","-o","run"],
                       stdout=stream,stderr=stream,check=True,timeout=min(45,stop-time.time()))
    elapsed=time.monotonic()-start
    binary=sha256(Path("run").read_bytes()).hexdigest()
    with Path("results.txt").open("wb") as output:
        start=time.monotonic()
        subprocess.run(["./run","0","12"],stdout=output,stderr=output,check=True,timeout=stop-time.time())
    return dict(binary=binary,build=elapsed,seconds=time.monotonic()-start,
                sources=config["sources"],digest=sha256(Path("results.txt").read_bytes()).hexdigest())


try:
    result=main()
except Exception:
    result=dict(error=traceback.format_exc()[-820:])
    if Path("build.log").exists():
        result["build_tail"]=Path("build.log").read_text(errors="replace")[-1100:]
Path("report.tmp").write_text(json.dumps(result))
os.replace("report.tmp","report.json")
