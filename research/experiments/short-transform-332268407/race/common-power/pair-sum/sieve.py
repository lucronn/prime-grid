"""Compile and replay the exact odd-multiplicity mask with independent controls."""

from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import sys


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "sieve.cpp"
M = 332_192_808


def generate(executable, m, width, bound):
    run = subprocess.run([str(executable), str(m), str(width), str(bound)],
                         check=True, capture_output=True)
    length = (1 << width) // 8
    assert len(run.stdout) == 2 * length and sys.byteorder == "little"
    return run.stdout[:length], run.stdout[length:], [int(v) for v in run.stderr.split()]


def flag(row, j):
    return row[j // 8] >> (j % 8) & 1


def summary(row):
    classes = []
    for i in range(4):
        table = bytes((v & (17 << i)).bit_count() for v in range(256))
        classes.append(sum(row.translate(table)))
    return {"by_class": classes, "kept": sum(classes), "sha256": sha256(row).hexdigest()}


def controls(executable):
    results = []
    for m, width, bound in [(10, 6, 251), (12, 8, 251), (14, 9, 313)]:
        possible, rough, stats = generate(executable, m, width, bound)
        raw = primes = higher = 0
        for j in range(1 << width):
            n = 1 + ((2 * j + 1) << m)
            assert isqrt(n) ** 2 != n
            pairs = sum(n % d == 0 for d in range(1, isqrt(n) + 1, 2))
            if pairs % 2:
                raw += 1
                assert flag(possible, j)
            if pairs == 1:
                primes += 1
                assert flag(rough, j)
            assert flag(rough, j) == all(n % d for d in range(3, bound + 1, 2))
            higher += any(n % d ** 3 == 0 for d in range(3, bound + 1, 2))
        results.append({"m": m, "count": 1 << width, "raw": raw, "primes": primes,
                        "cube_divisor": higher, "higher_odd_removed": stats[-1]})
    return results


def production(executable):
    possible, rough, stats = generate(executable, M, 27, 1 << 27)
    eligible, first_rough, primes, checks, unproved, higher = stats
    assert first_rough == 13_584_659
    assert unproved == 0
    assert all(p & r == r for p, r in zip(possible, rough))
    return {"m": M, "width": 27, "bound": 1 << 27,
            "possible_at_65536": eligible, "rough_at_65536": first_rough,
            "odd_primes": primes, "cross_checks": checks, "unproved": unproved,
            "higher_odd_removed": higher, "possible": summary(possible),
            "rough": summary(rough)}


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--record"])
    with TemporaryDirectory(dir=HERE) as tmp:
        exe = Path(tmp) / "sieve"
        subprocess.run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                        str(SOURCE), "-o", str(exe)], check=True)
        result = {"source": sha256(SOURCE.read_bytes()).hexdigest(),
                  "controls": controls(exe), "full": production(exe)}
    report = HERE / "sieve.json"
    if sys.argv[1:]:
        with report.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(report.read_text())
    print(json.dumps(result, indent=2))
