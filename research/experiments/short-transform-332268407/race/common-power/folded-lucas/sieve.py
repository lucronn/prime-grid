"""Reproduce the Riesel survivor count and SHA-256 without saving the bitmap."""

from hashlib import sha256
import json
from math import isqrt
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "sieve.cpp"
REPORT = HERE / "sieve.json"
COUNT = 1 << 27
BASE = (1 << 30) + 1
EXPONENT = 332192808


def prime_stats(n):
    """Independently count and sum primes by sieving the distinct floor quotients."""
    root = isqrt(n)
    values = [n // i for i in range(1, root + 1)]
    values.extend(range(n // root - 1, 0, -1))
    counts = {v: v - 1 for v in values}
    totals = {v: v*(v+1)//2 - 1 for v in values}
    for p in range(2, root + 1):
        if counts[p] == counts[p-1]:
            continue
        # Remove p times the surviving integers starting at p. Descending
        # order keeps the smaller quotients at their pre-p values.
        for v in values:
            if v < p*p:
                break
            counts[v] -= counts[v // p] - counts[p-1]
            totals[v] -= p*(totals[v // p] - totals[p-1])
    return counts[n], totals[n]


def run(binary, count):
    start = perf_counter()
    completed = subprocess.run([binary, str(count)], capture_output=True, check=True)
    elapsed = perf_counter() - start
    primes, prime_sum, checks, kept, total = map(int, completed.stderr.split())
    raw = completed.stdout
    assert (primes, prime_sum) == prime_stats(count)
    assert len(raw) == count // 8
    bitmap = int.from_bytes(raw, "little")
    assert bitmap.bit_count() == kept
    report = dict(count=count, trial_limit=count, primes=primes, prime_sum=prime_sum,
                  verified_progressions=primes-2, verified_factor_hits=checks,
                  eliminated=count-kept, survivors=kept, survivor_multiplier_sum=total,
                  first_index=(bitmap & -bitmap).bit_length()-1, last_index=bitmap.bit_length()-1,
                  survivor_sha256=sha256(raw).hexdigest())
    return raw, report, elapsed


def small_controls(binary):
    positions = 0
    for count in (16, 64, 512, 2048):
        primes = [p for p in range(2, count+1)
                  if all(p % d for d in range(2, isqrt(p)+1))]
        residues = [(p, pow(2, EXPONENT, p)) for p in primes]
        raw, result, _ = run(binary, count)
        hits = total = 0
        for j in range(count):
            k = BASE + 6*j
            number = sum((k*x-1) % p == 0 for p, x in residues)
            assert (raw[j//8] >> (j % 8)) & 1 == (number == 0)
            hits += number
            if not number:
                total += k
        assert result["verified_factor_hits"] == hits
        assert result["survivor_multiplier_sum"] == total
        positions += count
    return positions


def cube_counts(raw, survivors):
    """Remove k=x^3 because x*2^(m/3)-1 divides the candidate."""
    assert EXPONENT % 3 == 0 and BASE + 6*(COUNT-1) < (1 << 11)**3
    noncubes = bytearray(raw)
    cubes = 0
    surviving_roots = []
    for x in range(1, 1 << 11):
        j, remainder = divmod(x**3 - BASE, 6)
        if remainder or not 0 <= j < COUNT:
            continue
        cubes += 1
        byte, bit = divmod(j, 8)
        if raw[byte] & (1 << bit):
            surviving_roots.append(x)
            noncubes[byte] &= ~(1 << bit)
    kept = int.from_bytes(noncubes, "little").bit_count()
    assert kept == survivors - len(surviving_roots)
    return dict(cube_multipliers=cubes, surviving_cubes=len(surviving_roots),
                surviving_cube_roots=surviving_roots, noncube_survivors=kept,
                noncube_survivor_sha256=sha256(noncubes).hexdigest())


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("run with assertions enabled and at most --record")
    os.nice(19)
    assert EXPONENT % 2 == 0 and BASE % 6 == 5
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "sieve"
        subprocess.run(["c++", "-O3", "-std=c++17", SOURCE, "-o", binary], check=True)
        controls = small_controls(binary)
        raw, result, elapsed = run(binary, COUNT)
    result.update(cube_counts(raw, result["survivors"]))
    result.update(m=EXPONENT, k0=BASE, stride=6, control_positions=controls,
                  bitmap_encoding="one survivor bit per j, least significant bit first in each byte",
                  cpp_sha256=sha256(SOURCE.read_bytes()).hexdigest())
    if sys.argv[1:]:
        with REPORT.open("x") as stream:
            json.dump(dict(**result, sieve_and_pipe_seconds=elapsed), stream, indent=2)
            stream.write("\n")
    saved = json.loads(REPORT.read_bytes())
    saved.pop("sieve_and_pipe_seconds")
    assert saved == result
    print(json.dumps(dict(**result, sieve_and_pipe_seconds=elapsed), indent=2))


if __name__ == "__main__":
    main()
