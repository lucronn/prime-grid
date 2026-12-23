"""Build the single-core GMP check and verify the fixed-width SHA-256 ledger."""
import json
import os
from pathlib import Path
import resource
import shlex
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parent
PROJECT = Path.home() / "Projects/eff-prime-search"
P = 337223773


def cpu_limit():
    resource.setrlimit(resource.RLIMIT_CPU, (9, 9))


def main():
    os.nice(18)
    flags = subprocess.check_output(
        ["pkg-config", "--cflags", "--libs", "gmpxx", "mpfr", "libcrypto"], text=True
    )
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        binary = Path(temp) / "prefix"
        subprocess.run(["clang++", "-std=c++20", "-O2", "-I", PROJECT,
                        ROOT / "prefix.cpp", "-o", binary, *shlex.split(flags)], check=True)
        rows = []
        with subprocess.Popen([binary], stdout=subprocess.PIPE, text=True,
                              preexec_fn=cpu_limit) as proc:
            for line in proc.stdout:
                rows.append(json.loads(line))
                print(line.strip(), flush=True)
        if proc.returncode or [row["i"] for row in rows] != [27, 28, 29]:
            raise RuntimeError(f"incomplete prefix check, exit {proc.returncode}")
    result = dict(exponent=P, base=3, width_bytes=(P+7)//8, order="big", rows=rows)
    ledger = ROOT / "hashes.json"
    if ledger.exists():
        if json.loads(ledger.read_bytes()) != result:
            raise RuntimeError("prefix hash mismatch")
    else:
        ledger.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
