"""Verify a single CPU continuation against the independent GMP control."""
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
import time

root = Path(__file__).resolve().parent
controls = root.parent / "idle-stream"
sys.path.insert(0, str(root.parent.parent / "prmers-handoff/vendor"))
import gmpy2

p = 332268407
origin, target = 15543, 15607
expected_control = "8ef1c18ae42cdca9e6ffe339f03c0535bb7eaaf45c59a60212ffaead64bd3582"
output = root / f"checked-{target}"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def resources():
    require(b"AC Power" in subprocess.check_output(["/usr/bin/pmset", "-g", "batt"], timeout=5),
            "Mac on battery")
    state = subprocess.check_output(["/usr/sbin/sysctl", "-n", "kern.memorystatus_vm_pressure_level"],
                                    timeout=5).strip()
    require(state in (b"1", b"2"), "insufficient memory")
    return state == b"1"


def power(key, path, inputs):
    staged = root / f"power-{target}-{key}"
    name = "output.bin"
    if staged.exists():
        record = json.loads((staged / "power.json").read_bytes())
        require(record["inputs"] == inputs and record["key"] == key and
                record["sha256"] == digest(staged / name), "inconsistent partial power")
        return record
    mode = int(key == "d")
    args = [str(root / "marin-blocks"), "-m", str(p), "-prp", "3", "-fft", "20M", "-radset", "0",
            "-iters", "64", "-shift", "0", "-nthread", "1"]
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        work = Path(tmp)
        (work / "input.bin").symlink_to(path)
        (work / "power.txt").write_text(f"{origin} {mode}\n")
        log = work / "run.log"
        resources()
        began = time.monotonic()
        with log.open("wb") as stream, subprocess.Popen(args, cwd=work, stdout=stream,
                                                        stderr=subprocess.STDOUT) as task:
            try:
                while task.poll() is None:
                    try:
                        task.wait(timeout=4)
                    except subprocess.TimeoutExpired:
                        require(time.monotonic() - began < 600, "CPU interval time limit")
                        if not resources():
                            # Yield half the time while the OS reports elevated memory pressure.
                            task.send_signal(signal.SIGSTOP)
                            try:
                                time.sleep(4)
                            finally:
                                task.send_signal(signal.SIGCONT)
            finally:
                if task.poll() is None:
                    task.terminate()
                    try:
                        task.wait(timeout=6)
                    except subprocess.TimeoutExpired:
                        task.kill()
                        task.wait()
        elapsed = time.monotonic() - began
        text = log.read_text(errors="replace")
        require(task.returncode == 0, text[-1600:])
        checks = re.findall(rf"^POWER {origin} {target} {mode} max_roundoff ([0-9.]+)$", text, re.M)
        require(len(checks) == 1 and 0 < float(checks[0]) < 0.32, "wrong step or roundoff")
        require(digest(path) == inputs["hashes"][key], "input changed")
        require((work / name).stat().st_size == (p + 7) // 8, "truncated power")
        record = dict(key=key, inputs=inputs, sha256=digest(work / name),
                      elapsed=elapsed, max_roundoff=float(checks[0]))
        commit = work / "result"
        commit.mkdir()
        (work / name).rename(commit / name)
        log.rename(commit / "run.log")
        (commit / "power.json").write_text(json.dumps(record, indent=2))
        for item in commit.iterdir():
            with item.open("rb") as stream:
                os.fsync(stream.fileno())
        commit.rename(staged)
        print(f"Power {key} reached {target} in {elapsed:.2f} seconds", flush=True)
        return record


def run():
    require(not output.exists(), "already committed")
    receipt = controls / "gmp-control.json"
    require(digest(receipt) == expected_control, "unexpected GMP record")
    record = json.loads(receipt.read_bytes())
    require(record["exponent"] == p and origin + 64 == target, "wrong interval")
    start = record["checks"][str(origin)]["hashes"]
    files = ["build_blocks.py", "marin-blocks.h", "marin-blocks", "run_blocks.py", "mlucas-source.tar.gz"]
    sources = {name: digest(root / name) for name in files}
    inputs = dict(exponent=p, start=origin, target=target, hashes=start, sources=sources)
    initial = {"x": controls / f"gmp-{origin}.bin", "d": controls / f"gmp-product-{origin}.bin"}
    for key, path in initial.items():
        require(digest(path) == start[key], "invalid GMP control")
    powers = {key: power(key, path, inputs) for key, path in initial.items()}
    require(all(digest(root / name) == sha for name, sha in sources.items()), "driver changed")
    resources()
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        commit = Path(tmp) / "result"
        commit.mkdir()
        for key, info in powers.items():
            path = root / f"power-{target}-{key}" / "output.bin"
            require(digest(path) == info["sha256"], "partial power changed")
            os.link(path, commit / f"end-{key}.bin")
        modulus = (gmpy2.mpz(1) << p) - 1

        def read(path):
            v = gmpy2.mpz.from_bytes(path.read_bytes(), "big")
            require(0 < v < modulus, path.name)
            return v

        # D' from 64 squarings and a scalar multiply must equal D times the new X.
        require(digest(initial["d"]) == start["d"], "starting product changed")
        product = read(initial["d"]) * read(commit / "end-x.bin")
        folded = (product >> p) + (product & modulus)
        del product
        if folded >= modulus:
            folded -= modulus
        require(folded == read(commit / "end-d.bin"), "independent GMP product")
        result = dict(exponent=p, start=origin, checked=target, control_sha256=expected_control,
                      sources=sources, hashes={key: info["sha256"] for key, info in powers.items()},
                      max_roundoff=max(info["max_roundoff"] for info in powers.values()),
                      power_seconds=sum(info["elapsed"] for info in powers.values()),
                      gerbicz_li=True, gmp_product=True, utc=datetime.now(timezone.utc).isoformat())
        with (commit / "receipt.json").open("w") as stream:
            json.dump(result, stream, indent=2)
            stream.flush()
            os.fsync(stream.fileno())
        commit.rename(output)
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    with (root / "cpu.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run()
