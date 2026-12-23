"""Compare the first 64 squares of the existing parity worker with a new backend."""

import hashlib
import json
import math
from pathlib import Path
import re
from statistics import median
from tempfile import TemporaryDirectory


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run_baseline(guarded_run):
    parity = Path(__file__).resolve().parents[2]
    work = parity.parents[1] / "idle-stream"
    binary = parity / "checked-8m"
    binary_sha256 = digest(binary)
    controls = json.loads((work / "gmp-control.json").read_bytes())["checks"]
    prefixes = {"x": "", "d": "product-"}
    with TemporaryDirectory(dir=parity) as tmp:
        dest = Path(tmp)
        for key, prefix in prefixes.items():
            target = dest / f"segment-{prefix}15479.bin"
            target.hardlink_to(work / f"gmp-{prefix}15479.bin")
            if digest(target) != controls["15479"]["hashes"][key]:
                raise RuntimeError(f"Baseline input {key} differs from GMP at 15479")

        args = [str(binary), str(dest), "advance", "portable", "15479", "1"]
        log = guarded_run(args, dest)
        hashes = {key: digest(dest / f"segment-{prefix}15543.bin")
                  for key, prefix in prefixes.items()}
        if hashes != controls["15543"]["hashes"]:
            raise RuntimeError("Baseline residue or Gerbicz product differs from GMP at 15543")

    lines = log.splitlines()
    if [line for line in lines if line.startswith("PASS ")] != [
        "PASS restored residue", "PASS restored Gerbicz product",
        "PASS cumulative base-3 Gerbicz identity", "PASS checked segment 15479..15543",
    ]:
        raise RuntimeError("Incomplete baseline segment")
    counters = re.findall(r"^PARITY corrections=(\d+) near_limit=(\d+)$", log, re.M)
    if len(counters) != 1 or counters[0][1] != "0":
        raise RuntimeError("Missing baseline counters or coefficient near range limit")

    # The remaining ARITHMETIC lines belong to the Gerbicz check. Each worker
    # duration covers an eight-square group and excludes the pacing sleep.
    groups = [line for line in lines if line.startswith("ARITHMETIC ")][:8]
    times = []
    for line in groups:
        match = re.fullmatch(r"ARITHMETIC 1 8 (\d+(?:\.\d+)?)", line)
        if not match:
            raise RuntimeError(f"Unexpected baseline timing group: {line}")
        times.append(float(match[1]) / 8)
    if len(times) != 8 or not all(math.isfinite(ms) and ms > 0 for ms in times):
        raise RuntimeError("Invalid baseline square timings")
    if digest(binary) != binary_sha256:
        raise RuntimeError("Baseline binary changed during the benchmark")
    stats = dict(wall_ms_per_square=times, median_ms=median(times), binary_sha256=binary_sha256,
                 origin=15479, end=15543, hashes=hashes, corrections=int(counters[0][0]),
                 near_limit=0, log_sha256=hashlib.sha256(log.encode()).hexdigest())
    return stats, log
