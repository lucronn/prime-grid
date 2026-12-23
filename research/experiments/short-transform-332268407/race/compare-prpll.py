"""Time and verify the worker protocol on the same dense 128-step CPU block."""
from pathlib import Path
import fcntl
import hashlib
import json
import statistics
import subprocess
import sys
import tempfile
import time

root = Path(__file__).resolve().parent
work = root.parent / "idle-stream"
control = root.parent / "cpu-dwt/checked-15607"
results = root / "metal-replay"
executables = {"marin": root / "planar-limbs-compact-checked-read/fused",
               "metal": root / "checked-prpll/build-metal/prpll"}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare(name, index):
    binary = executables[name]
    fault = index == "fault"
    report = results / f"{name}-{index}"
    with tempfile.TemporaryDirectory(dir=results) as tmp:
        dest = Path(tmp)
        pairs = {"x": "", "d": "product-"}
        sources = json.loads((work / "gmp-control.json").read_text())["checks"]["15479"]["hashes"]
        for key, prefix in pairs.items():
            source = work / f"gmp-{prefix}15479.bin"
            target = dest / f"segment-{prefix}15479.bin"
            if digest(source) != sources[key]:
                raise ValueError("invalid input register")
            if fault and key == "d":
                data = bytearray(source.read_bytes())
                data[-1] ^= 1
                target.write_bytes(data)
            else:
                target.hardlink_to(source)
        log = report.with_suffix(".log")
        with log.open("wb") as out:
            start = time.monotonic()
            proc = subprocess.run(["nice", "-n", "16", binary, dest, "advance", "portable", "15479", "2"],
                                  cwd=dest, stdout=out, stderr=subprocess.STDOUT, timeout=115)
            total = time.monotonic() - start
        lines = log.read_text().splitlines()
        print("\n".join(lines[-4:]), flush=True)
        check = "cumulative base-3 Gerbicz identity"
        if fault:
            if not proc.returncode or "mismatch in " + check not in lines or list(dest.glob("*15607*")):
                raise ValueError("failed to reject damaged input")
            print("PASS one-bit fault rejected before save")
            return
        if proc.returncode or lines[-2:] != ["PASS " + check, "PASS checked segment 15479..15607"]:
            raise ValueError("incomplete computation")
        times = [line.split() for line in lines if line.startswith("ARITHMETIC ")]
        if sum(int(row[2]) for row in times) != 192:
            raise ValueError("incomplete timing")
        observed = {k: digest(dest / f"segment-{prefix}15607.bin") for k, prefix in pairs.items()}
        expected = json.loads((control / "receipt.json").read_text())["hashes"]
        if observed != expected:
            raise ValueError("full-value mismatch")
        median = statistics.median(float(t[3]) / 8 for t in times if t[2] == "8")
        data = dict(origin=15479, step=15607, full_matches=observed, sources=sources,
                    worker=digest(binary), median_ms=median, seconds_with_sleeps=total, log=digest(log))
        report.with_suffix(".json").write_text(json.dumps(data, indent=2) + "\n")
        print(f"{name} {index} PASS full pair, {median:.4f} ms per square, {total:.2f} s wall", flush=True)


def stream():
    sys.path.insert(0, str(root.parent))
    import idle_search
    records = {}
    with (idle_search.production / "worker.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for name in ("metal", "marin"):
            dest = results / (name + "-17527")
            dest.mkdir(exist_ok=True)
            if list(dest.glob("*17527*")):
                raise ValueError("use a fresh directory for each timing")
            for step in (15479, 15543):
                for key, prefix in (("x", ""), ("d", "product-")):
                    source = work / f"gmp-{prefix}{step}.bin"
                    path = dest / (("segment-" if step == 15479 else "gmp-") + prefix + str(step) + ".bin")
                    if not path.exists():
                        path.hardlink_to(source)
                    if digest(path) != json.loads((work / "gmp-control.json").read_text())["checks"][str(step)]["hashes"][key]:
                        raise ValueError("unexpected input or GMP control")
            cmd = ["nice", "-n", "16", executables[name], dest, "stream", "15479", "17527", "gmp-control"]
            if not idle_search.available():
                raise RuntimeError("Mac active or on battery")
            log = dest / "stream.log"
            start = time.monotonic()
            with log.open("wb") as out, subprocess.Popen(cmd, cwd=dest, stdin=subprocess.DEVNULL,
                    stdout=out, stderr=subprocess.STDOUT, pass_fds=(lock.fileno(),)) as proc:
                try:
                    while proc.poll() is None:
                        try:
                            proc.wait(timeout=0.75)
                        except subprocess.TimeoutExpired:
                            if time.monotonic() - start > 140 or not idle_search.available():
                                raise RuntimeError("timeout or end of idle window")
                finally:
                    if proc.poll() is None:
                        proc.kill()
            elapsed = time.monotonic() - start
            passes = [line for line in log.read_text().splitlines() if line.startswith("PASS ")]
            if proc.returncode or passes != ["PASS restored residue", "PASS restored Gerbicz product",
                    "PASS GMP residue", "PASS GMP product", "PASS cumulative base-3 Gerbicz identity",
                    "PASS checked segment 15479..17527"]:
                raise ValueError(f"{name} stream failed")
            hashes = {k: digest(dest / f"segment-{prefix}17527.bin") for k, prefix in (("x", ""), ("d", "product-"))}
            records[name] = dict(worker=digest(executables[name]), hashes=hashes, seconds=elapsed, log=digest(log))
            print(name, records[name], flush=True)
        if records["metal"]["hashes"] != records["marin"]["hashes"]:
            raise ValueError("different 2048-step results")
        (results / "stream.json").write_text(json.dumps(records, indent=2) + "\n")
        print("PASS 2048-step comparison")


if __name__ == "__main__":
    results.mkdir(exist_ok=True)
    for spec in sys.argv[1:]:
        if spec == "stream":
            stream()
        else:
            compare(*spec.split("-"))
