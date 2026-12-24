"""Exercise the separate and coupled sign kernels on the same CPU and inputs."""

import argparse
import os
import subprocess
from itertools import product
from math import gcd, prod
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_family_four_dual_norm as grid


LABELS = (
    (928746, 8019, 0, 1),
    (34626, 646352, 0, 1),
    (916592, 57287, 1, 1),
    (81020, 648160, 1, 1),
    (922270, 92227, 2, 1),
    (130428, 652140, 2, 1),
    (924480, 102720, 2, 0),
    (131094, 655470, 2, 0),
)
SIZES = (256, 2048, 16384)
FIELDS = grid.VARIABLE+grid.FIXED


def first_weight(x, y, coupled):
    """Check the guard with repeated multiplication in the quadratic order."""
    a, b = x, y
    for _ in range(3):
        a, b = a*a+2*b*b, 2*a*b
    c, d = a*a+2*b*b, 2*a*b
    width = 7695 if coupled else 5413
    tail = (grid.M if coupled else grid.M//2)*(2*(a+2*b)+1)
    for k, amplification in enumerate((1, 3, 7)):
        credit = 995*prod(FIELDS)-1000*tail*amplification
        if credit > 0 and (width*1000)**2*(c*c+2*d*d) < credit**2:
            return k
        c, d = 2*d-c, c-d
    return 3


def inputs():
    assert len(set(FIELDS)) == len(FIELDS) == 11
    assert all(fmpz(q).is_prime() and (q-1) % 2**19 == 0 for q in FIELDS)
    assert max(SIZES) <= 2**19
    progression = [q for q in range(8*grid.M+1, 2**36, 8*grid.M) if fmpz(q).is_prime()]
    assert len(progression) == 167 and grid.M == 2**22
    for x, y, k, both in LABELS:
        s = gcd(x, y)
        delta = 2 if (x//s) % 2 == 0 else 1
        assert x % 2 == 0 and grid.H_MIN <= abs(x*x-2*y*y) < s**4*delta**2
        assert first_weight(x, y, False) == k
        assert first_weight(x, y, True) == (k if both else 3)
        for q in progression:
            a, b = x, y
            for _ in range(22):
                a, b = (a*a+2*b*b) % q, 2*a*b % q
            for sign in (-1, 1):
                u, v = a*a+2*b*b+1+2*sign*b, 2*a*b+sign*a
                assert (u*u-2*v*v) % q
    print("Checked labels, fields, progression primes", len(LABELS), len(FIELDS), len(progression))
    return "".join(" ".join(map(str, row))+"\n" for row in (FIELDS, *LABELS))


def invoke(source, binary, data, check, args=()):
    """Build and run one of the two CPU arithmetic replays."""
    prefix = Path(os.getenv("GMP_PREFIX", "/opt/homebrew/opt/gmp"))
    build = [os.getenv("CXX", "clang++"), "-std=c++17", "-Wall", "-Wextra",
             "-isystem", f"{prefix}/include", f"-L{prefix}/lib"]
    flags = ["-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all"] if check else ["-O3"]
    subprocess.run([*build, *flags, source, "-lgmpxx", "-lgmp", "-o", binary], check=True)
    command = [binary, "--check"] if check else [binary]
    result = subprocess.run([*command, *args], input=data,
                            stdout=subprocess.PIPE, text=True, check=True)
    return result.stdout.splitlines()


def run(binary, data, check):
    header, *rows = invoke(Path(__file__).with_suffix(".cpp"), binary, data, check)
    kind, steps, endpoints, mixed, ticks = header.split()
    assert kind == "walks" and int(steps) > int(mixed) > 0 and int(endpoints) == 84
    print("UBSan" if check else "Optimized", header)
    if check:
        assert not rows
    return header, rows, int(ticks)


def report(rows, ticks):
    samples = {}
    xs = [x for x, _, _, paired in LABELS if paired]
    for row in rows:
        name, *cells = row.split()
        n, x, trial, grouping, *times = map(int, cells)
        key = n, x, trial, grouping
        assert name == "sample" and key not in samples
        assert len(times) == 4 and 0 < times[0] <= times[1] and 0 < times[2] <= times[3]
        samples[key] = times
    assert set(samples) == set(product(SIZES, xs, range(6), range(2)))
    print("Timing rows", len(samples))
    print("Ratios coupled / separate, CPU core, CPU all, wall core, wall all")
    for n in SIZES:
        for labels in [[x] for x in xs]+[xs]:
            pairs = [(samples[n, x, t, 0], samples[n, x, t, 1]) for x in labels for t in range(6)]
            totals = [[sum(pair[g][i] for pair in pairs) for i in range(4)] for g in range(2)]
            ratios = [b/a for a, b in zip(*totals, strict=True)]
            print(n, labels[0] if len(labels) == 1 else "pooled", *(f"{r:.6f}" for r in ratios))
            if len(labels) > 1:
                print("Coupled wins", *(sum(b[i] < a[i] for a, b in pairs) for i in range(4)))
                print("Core CPU seconds separate, coupled", *(row[0]/ticks for row in totals))


def price():
    base, quota = 1_540_626, 1_522_712
    for fraction in (36/86, (36/86)**2):
        pairs = int(669_232*fraction)
        print("Intact pairs, pair price for 1% at individual price 1 or 1.01",
              pairs, *(f"{(0.99*base-(quota-2*pairs)*cost)/pairs:.8f}"
                       for cost in (1, 1.01)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    data = inputs()
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"signs"
        checked, _, _ = run(binary, data, True)
        if args.check_only:
            return
        optimized, rows, ticks = run(binary, data, False)
        assert optimized == checked
        report(rows, ticks)
    price()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
