"""One short CUDA arithmetic measurement in the project's existing T4 lease."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
import traceback


def run():
    config = json.loads(Path("config.json").read_bytes())
    stop = config["stop"]-10
    for name,digest in config["sources"].items():
        if sha256(Path(name).read_bytes()).hexdigest()!=digest:
            raise ValueError("different file: "+name)

    def command(args,seconds,output="build.log"):
        remaining = stop-time.time()
        if remaining<=0:
            raise TimeoutError("no runtime left")
        with Path(output).open("ab") as f:
            subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,timeout=min(seconds,remaining),check=True)

    compiler = next(c for c in ("g++-13","g++-12","g++-11","g++") if shutil.which(c))
    started = time.monotonic()
    include = []
    libraries = ["-lgmpxx","-lgmp"]
    if not Path("/usr/include/gmpxx.h").exists():
        command(["apt-get","download","libgmp-dev","libgmpxx4ldbl"],35)
        for deb in Path().glob("*.deb"):
            command(["dpkg-deb","-x",str(deb),"."],10)
        include = ["-Iusr/include","-Iusr/include/x86_64-linux-gnu"]
        libraries = ["usr/lib/x86_64-linux-gnu/libgmpxx.a","usr/lib/x86_64-linux-gnu/libgmp.a"]
    command([compiler,"-std=c++17","-O3",*include,"-c","validate.cpp","-o","validate.o"],25)
    command(["nvcc","-ccbin",compiler,"-std=c++17","-O3","-arch=sm_75","-Xptxas=-v",
             "bench.cu","validate.o",*libraries,"-o","bench"],55)
    built = time.monotonic()
    command(["./bench"],140,"results.txt")
    elapsed = time.monotonic()-started
    raw = Path("results.txt").read_bytes()
    if not raw.endswith(b"PASS\n"):
        raise ValueError("incomplete benchmark")
    return dict(seconds=elapsed,build_seconds=built-started,compiler=compiler,
                digest=sha256(raw).hexdigest(),sources=config["sources"],
                executable=sha256(Path("bench").read_bytes()).hexdigest(),
                resources=Path("build.log").read_text(errors="replace")[-9000:])


try:
    result = run()
except Exception:
    result = dict(error=traceback.format_exc()[-1200:])
    if Path("build.log").exists():
        result["build_tail"] = Path("build.log").read_text(errors="replace")[-2000:]
Path("report.tmp").write_text(json.dumps(result))
os.replace("report.tmp","report.json")
