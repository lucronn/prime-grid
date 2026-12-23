"""One low-priority exact CPU square with a limited running time."""
import json
import os
from pathlib import Path
import resource
import shlex
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def limits():
    resource.setrlimit(resource.RLIMIT_CPU, (18, 18))


def check():
    os.nice(18)
    flags = subprocess.check_output(["pkg-config", "--cflags", "--libs", "gmpxx", "libcrypto"], text=True)
    with tempfile.TemporaryDirectory() as scratch:
        exe = Path(scratch) / "dense"
        subprocess.run(["clang++", "-std=c++20", "-O2", "-Wall", "-Wextra", HERE/"dense.cpp",
                        "-o", exe, *shlex.split(flags)], check=True)
        row = json.loads(subprocess.check_output([exe], preexec_fn=limits, timeout=36))
    expected = json.loads((HERE.parent/"prefix/hashes.json").read_bytes())
    for item in expected["rows"]:
        if item["i"] in (28, 29) and row["x"+str(item["i"])] != item["sha256"]:
            raise ValueError("GMP mismatch")
    if not 0 < row["missed_by_guard"] <= row["wraps"] == row["recovered"]:
        raise ValueError("invalid recovery")
    return row


if __name__ == "__main__":
    row = check()
    path = HERE/"dense.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(row, out, indent=2)
    if path.exists() and json.loads(path.read_bytes()) != row:
        raise ValueError("replay changed")
    print(row)
