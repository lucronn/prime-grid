"""Recompute one CUDA interval and supply an independent full-value control beyond it."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

work = Path(__file__).resolve().parent
out = work / "idle-stream"
folder = work.parent / "colab-prp-332268407"
sys.path[:0] = [str(work.parent / "prmers-handoff/vendor"), str(work.parent / "prp-332268407")]
import gmpy2 as g
from prmers_handoff import write_json, digest

p = 332268407
width = (p + 7) // 8
report_sha = "447f1418ea1d7ec1921a8846e5e5412691aa0a3c2ff92e67ed5c9bd31aecc319"


def read(path, expected):
    data = path.read_bytes()
    if len(data) != width or hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"corrupt register {path.name}")
    return g.mpz.from_bytes(data, "big")


def store(path, value):
    data = value.to_bytes(width, "big")
    hashed = hashlib.sha256(data).hexdigest()
    if path.exists():
        if digest(path) != hashed:
            raise ValueError(f"conflicting output {path.name}")
    else:
        partial = path.with_suffix(".pending")
        partial.write_bytes(data)
        partial.replace(path)
    return hashed


def fold(product, modulus):
    value = (product & modulus) + (product >> p)
    return value - modulus if value >= modulus else value


def run():
    manifest = folder / "verified-transfer.json"
    if digest(manifest) != report_sha:
        raise ValueError("unknown CUDA transfer")
    expected = json.loads(manifest.read_bytes())["hashes"]
    if expected != json.loads((folder / "integer-check.json").read_bytes())["hashes"]:
        raise ValueError("the CUDA and integer controls disagree")
    receipt = out / "gmp-control.json"
    record = dict(exponent=p, source=report_sha, gmp=g.mp_version(), start=15415, checks={})
    start = 15415
    if receipt.exists():
        record = json.loads(receipt.read_bytes())
        if record["source"] != report_sha or record["exponent"] != p:
            raise ValueError("wrong control")
        start = 15479
    prefix = out / "gmp" if start == 15479 else folder / "segment"
    x = read(Path(f"{prefix}-{start}.bin"), expected[f"x-{start}.bin"])
    d = read(Path(f"{prefix}-product-{start}.bin"), expected[f"d-{start}.bin"])
    modulus = (g.mpz(1) << p) - 1
    begin = time.monotonic()
    for step in range(start + 1, 15544):
        if (step - 15416) % 4 == 0:
            while b"AC Power" not in subprocess.check_output(["/usr/bin/pmset", "-g", "batt"], timeout=4):
                time.sleep(20)
        square = g.square(x)
        x = fold(square, modulus)
        if step in (15416, 15479, 15543) and x != square % modulus:
            raise ValueError("direct remainder differs from Mersenne fold")
        del square
        if (step - 15415) % 8 == 0:
            print(step, round(time.monotonic() - begin, 2), "seconds", flush=True)
        if step % 64 != p % 64:
            continue
        d = fold(d * x, modulus)
        pair = {"x": store(out / f"gmp-{step}.bin", x), "d": store(out / f"gmp-product-{step}.bin", d)}
        if step == 15479 and any(pair[key] != expected[f"{key}-{step}.bin"] for key in pair):
            raise ValueError("GMP differs from the CUDA and integer transform control")
        record["checks"][str(step)] = {"elapsed_seconds": time.monotonic() - begin, "hashes": pair}
        write_json(receipt, record)
        print(step, pair, flush=True)


if __name__ == "__main__":
    with (out / "gmp.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run()
