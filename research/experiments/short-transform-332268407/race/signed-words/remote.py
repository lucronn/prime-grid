"""Compile the signed sieve on a Colab T4 and export checked bitmaps."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import time
import traceback
import zlib


def main():
    config = json.loads(Path("config.json").read_bytes())
    stop = config["stop"] - 40
    for name, digest in config["sources"].items():
        if sha256(Path(name).read_bytes()).hexdigest() != digest:
            raise ValueError("source hash mismatch")
    start = time.monotonic()
    with Path("build.log").open("wb") as log:
        subprocess.run(["nvcc", "-O3", "-std=c++17", "-arch=sm_75", "run.cu", "-o", "run"],
                       stdout=log, stderr=log, check=True, timeout=min(50, stop-time.time()))
    built = time.monotonic()
    with Path("results.txt").open("wb") as log:
        subprocess.run(["./run"], stdout=log, stderr=log, check=True, timeout=stop-time.time())
    done = time.monotonic()
    names = ["bits26", "bits31", "row26", "row31"]
    files = {name:Path(name).read_bytes() for name in names}
    if list(map(len, files.values())) != [1<<24, 1<<24, 1<<15, 1<<15]:
        raise ValueError("bitmap or factor list truncated")
    if any(y & ~x for x,y in zip(files["bits26"], files["bits31"])):
        raise ValueError("a rejected input was reinstated")
    # The two grids share most bits. Export only new exclusions in the second.
    delta = bytes(x^y for x,y in zip(files["bits26"], files["bits31"]))
    archive = zlib.compress(files["bits26"] + delta + files["row26"] + files["row31"], 4)
    pieces = []
    for i in range(0, len(archive), 4<<20):
        chunk = archive[i:i+(4<<20)]
        Path(f"piece-{len(pieces)}").write_bytes(chunk)
        pieces.append(sha256(chunk).hexdigest())
    return dict(build=built-start, seconds=done-built, sources=config["sources"],
                digest=sha256(Path("results.txt").read_bytes()).hexdigest(),
                binary=sha256(Path("run").read_bytes()).hexdigest(),
                hashes={name:sha256(data).hexdigest() for name,data in files.items()},
                pieces=pieces, archive=sha256(archive).hexdigest())


try:
    report = main()
except Exception:
    report = dict(error=traceback.format_exc()[-1000:])
    if Path("build.log").is_file():
        report["build_tail"] = Path("build.log").read_text(errors="replace")[-1400:]
Path("report.tmp").write_text(json.dumps(report))
os.replace("report.tmp", "report.json")
