"""Isolated AC/idle-only comparison with GMP and the 9M and Marin endpoints."""
import fcntl
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

here = Path(__file__).resolve().parent
race = here.parent.parent
sys.path.insert(0, str(race.parent))
import idle_search

work = idle_search.work
controls = json.loads((work / "gmp-control.json").read_bytes())["checks"]
prior = json.loads((race / "metal-replay/stream.json").read_bytes())
q = 4294967279


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inputs(dest, damage):
    for k in (15479, 15543):
        for key, prefix in (("x", ""), ("d", "product-")):
            src = work / f"gmp-{prefix}{k}.bin"
            require(digest(src) == controls[str(k)]["hashes"][key], "changed GMP source")
            target = dest / (("segment-" if k == 15479 else "gmp-") + prefix + str(k) + ".bin")
            if damage and k == 15479 and key == "d":
                data = bytearray(src.read_bytes())
                data[-1] ^= 1
                target.write_bytes(data)
            else:
                target.hardlink_to(src)


def compare(mode, dest, lock):
    wrap = mode == "wrap"
    damage = mode == "damage"
    end = 17527 if mode == "replay" else 15543
    binary = here / ("wrap" if wrap else "normal") / "checked-8m"
    args = ["advance", "portable", "15479", "1"] if damage else ["stream", "15479", str(end), "gmp-control"]
    inputs(dest, damage)
    log = dest / "test.log"
    require(idle_search.available(), "requires AC and 10 minutes idle")
    start = time.monotonic()
    with log.open("wb") as out, subprocess.Popen(
            ["nice", "-n", "18", binary, dest, *args], cwd=dest, stdin=subprocess.DEVNULL,
            stdout=out, stderr=subprocess.STDOUT, pass_fds=(lock.fileno(),)) as proc:
        try:
            while proc.poll() is None:
                try:
                    proc.wait(timeout=0.75)
                except subprocess.TimeoutExpired:
                    require(time.monotonic() - start < 60 and idle_search.available(),
                            "benchmark window ended")
        finally:
            if proc.poll() is None:
                proc.kill()
    seconds = time.monotonic() - start
    text = log.read_text()
    print(text[-1050:], flush=True)
    result = dict(mode=mode, origin=15479, end=end, seconds=seconds,
                  binary_sha256=digest(binary), log_sha256=digest(log))
    products = re.findall(r"^PRODUCT step=(\d+) x=(\d+) y=(\d+) z=(\d+) diff=(\d+) near_limit=(\d+)$", text, re.M)
    require(len(products) == (end - 15479) // 64, "wrong product count")
    for i, row in enumerate(products):
        k, x, y, z, diff, guard = map(int, row)
        require(k == 15543 + 64*i and all(0 < v < q for v in (x, y, z)), "invalid checksum")
        require((z - x*y) % q == diff == (1879048448 if wrap else 0) and not guard, "incorrect syndrome")
    require(text.count("PASS recovered product from GMP") == int(wrap), "wrong recovery count")
    result.update(products=len(products), recoveries=int(wrap), first_product=list(map(int, products[0])))
    files = {key: dest / f"segment-{prefix}{end}.bin" for key, prefix in (("x", ""), ("d", "product-"))}
    if damage:
        require(proc.returncode == 1 and "mismatch in cumulative base-3 Gerbicz identity" in text
                and not list(dest.glob(f"segment-*{end}*")), "damaged input accepted or wrong failure")
        result.update(rejected_before_save=True)
    else:
        checks = ["restored residue", "restored Gerbicz product"]
        if wrap:
            checks += ["raw product differs from GMP by exactly one CRT modulus", "recovered product from GMP"]
        checks += ["GMP residue", "GMP product", "cumulative base-3 Gerbicz identity", f"checked segment 15479..{end}"]
        require(proc.returncode == 0 and re.findall(r"^PASS (.*)$", text, re.M) == checks, "incomplete replay")
        counts = re.findall(r"PARITY corrections=(\d+) near_limit=(\d+)", text)
        require(len(counts) == 1 and int(counts[0][0]) and counts[0][1] == "0", "invalid parity counters")
        hashes = {key: digest(path) for key, path in files.items()}
        expected = controls[str(end)]["hashes"] if end == 15543 else prior["metal"]["hashes"]
        require(hashes == expected, "incorrect pair")
        if end == 17527:
            require(hashes == prior["marin"]["hashes"] and int(counts[0][0]) == 2407, "reference mismatch")
        result.update(hashes=hashes, corrections=int(counts[0][0]), near_limit=0)
    (here / f"{mode}.log").write_bytes(log.read_bytes())
    (here / f"{mode}.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"PASS {mode} in {seconds:.4f} s")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("control", "wrap", "damage", "replay"):
        raise SystemExit("expected control, wrap, damage or replay")
    with (idle_search.production / "worker.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with tempfile.TemporaryDirectory(dir=here) as tmp:
            compare(sys.argv[1], Path(tmp), lock)
