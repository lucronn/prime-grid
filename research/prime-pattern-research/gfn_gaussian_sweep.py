"""Physical split-prime survival capacities of all explicit Gaussian pivot rows."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import fmpz

from gfn_gaussian_check import DIRECT, HIGH, LOW, M, TRACE, signed_sample
from gfn_gaussian_conjugate import root
from gfn_gaussian_linear import inert_count, polytope_cost
from gfn_gaussian_pivots import JOBS, product_prices

LIMIT = HIGH//457
REFERENCE = {391: 1571511, 972: 2486656, 1083: 2606389, 1776: 3140864, 2494: 3489858}
SOURCE = Path(__file__).with_suffix(".cpp")
FLAGS = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror"]


def positions():
    return [q for q in range(1+4*M, 1 << 36, 4*M) if fmpz(q).is_prime()]


def sweep(folder, primes, *, leading=None):
    path = folder/"sweep.bin"
    binary = folder/"sweep"
    run([*FLAGS, SOURCE, "-o", binary], check=True, timeout=30)
    lines = []
    for q in primes:
        i = root(q)
        lines.append(f"{q} {i} {-i*pow(2, -53*M//2, q) % q}")
    start = perf_counter()
    command = [binary, path]
    if leading is not None:
        command.append(leading)
    result = run(command, input="\n".join(lines), text=True,
                 stdout=PIPE, check=True, timeout=40)
    print(result.stdout, end="")
    print("Sweep elapsed", round(perf_counter()-start, 4))
    data = np.memmap(path, mode="r", dtype="<i4", shape=(17836, 3, 56))
    marks = np.memmap(path, mode="r", dtype="<u2", offset=data.nbytes)
    print("Histogram and first-position SHA", sha256(data).hexdigest(), sha256(marks).hexdigest())
    return data, marks


def largest(norm):
    return max((int(p)**(2 if p % 4 == 3 else 1) for p, _ in fmpz(norm).factor()), default=1)


def bases():
    start = 0
    offset = []
    for a in range(isqrt(HIGH)+1):
        bottom = 0 if a*a >= LOW else isqrt(LOW-1-a*a)+1
        top = isqrt(HIGH-a*a)
        offset.append(start-bottom)
        start += top-bottom+1
    return offset, start


def verify(folder, primes, marks):
    """All 4,096 earlier ranks by independent two-coordinate squaring."""
    ranks, rows = signed_sample()
    executable = folder/"direct"
    run([*FLAGS, "-x", "c++", "-", "-o", executable], input=DIRECT, text=True, check=True, timeout=30)
    inputs = [str(len(primes)), " ".join(map(str, primes))]
    inputs += [f"{a} {b} {s}" for a, b, s in rows]
    output = run([executable], input="\n".join(inputs), text=True, stdout=PIPE, timeout=25, check=True)
    hits = list(map(int, output.stdout.splitlines()))
    trace = np.empty(len(rows), dtype=[("rank", "<u4"), ("hit", "<u8")])
    trace["rank"], trace["hit"] = ranks, hits
    assert sha256(trace).hexdigest() == TRACE
    offset, size = bases()
    assert size == len(marks)
    checks = Counter()
    for (a, b, sign), q in zip(rows, hits, strict=True):
        p = largest(a*a+b*b)
        j = offset[a]+b if sign == 1 else offset[b]+a
        if p > LIMIT:
            assert not marks[j]
            continue
        actual = primes[marks[j]-1] if marks[j] else 0
        assert actual == q
        checks["checked"] += 1
        checks["strikes"] += q > 0
        checks["zero"] += p < 450
        checks["minus"] += sign == -1
    print("Reference checks", dict(checks))


def capacity(summary, zero):
    """Top partner sums via cumulative histograms of the 53 positive sizes."""
    counts = np.cumsum(summary[:, :2:-1], axis=1, dtype=np.int32)
    biggest = np.count_nonzero(counts, axis=1)
    fixed = 2*(np.maximum(summary[:, 0], biggest)+summary[:, 1])

    def cap(d):
        if d == 0:
            return zero
        scores = fixed+np.minimum(counts, d-1).sum(axis=1)
        # Each of the unlimited tail rows has score at most 106.
        ranked = np.maximum(scores, 106)
        return zero+int(np.partition(ranked, -d)[-d:].sum())//2

    return cap


def prices(data, marks, primes):
    inert = inert_count()
    for stage, bound in enumerate((0, 32, 36)):
        panel = data[:, stage]
        paired = int(panel[:, 2:].sum(axis=0) @ np.arange(54))
        assert paired % 2 == 0
        counts = int(panel[:, :2].sum())+paired//2
        if stage == 0:
            full = counts+341103
        hits = int(np.count_nonzero((marks != 0) & (marks <= bisect_right(primes, 1 << bound))))
        zero = full-counts-hits
        cap = capacity(panel, zero)
        observed = {d: cap(d) for d in REFERENCE}
        if stage == 0:
            assert observed == REFERENCE
        print("Bits, zero, bounds, 457 orientations", bound, zero, observed, panel[:2, 0].tolist())
        lo, hi = 0, 2494
        while hi-lo > 1:
            mid = (lo+hi)//2
            if cap(mid) < JOBS:
                lo = mid
            else:
                hi = mid
        assert cap(lo) < JOBS <= cap(hi)
        print("Dimension floor and adjacent capacities", hi, cap(lo), cap(hi))
        product_prices(polytope_cost(hi, inert))


def collision_probe(primes):
    """All free cofactors of the first large split generator, one fixed sign."""
    lower, upper = (LOW-1)//457+1, HIGH//457
    free = {n for n in range(lower, upper+1) if n % 3 and largest(n) < 450}
    points = []
    for x in range(1, isqrt(upper)+1):
        lo = isqrt(lower-1-x*x)+1 if x*x < lower else 0
        for y in range(lo, isqrt(upper-x*x)+1):
            if x*x+y*y in free:
                points.append((x, y))
    n = len(points)
    assert n == 5052
    rates = []
    same = double = 0
    for q in primes:
        if q >= 1 << 32:
            break
        i = root(q)
        u = (q-1)//M
        keys = [(pow(x+i*y, M, q), pow(x-i*y, M, q)) for x, y in points]
        a, b = zip(*keys, strict=True)
        assert Counter(a) == Counter(b)
        count = sum(v*(v-1) for v in Counter(a).values())
        overlap = sum(v*(v-1) for v in Counter(keys).values())
        same += count
        double += overlap
        mean = Fraction(n*(u-1)**2, u*u)
        second = Fraction(n*(n-1)*(u-2)**2+2*(u-2)*count+overlap, u*u)+mean
        variance = second-mean**2
        assert variance >= 0
        rates.append(float(variance/(mean*(1-mean/n))))
    print("Single-position q, same, both, variance ratios", len(rates), same, double,
          min(rates), max(rates))
    for bits in (32, 36):
        sizes = [(q-1)//M for q in primes if q < 1 << bits]
        mean = prod((1-1/u)**2 for u in sizes)
        twos = sum((u & -u).bit_length()-1 for u in sizes)
        print("Cut, mean, expected count, joint max denominator v2, independent v2",
              bits, mean, mean*n, 2*twos, 4*twos)


def main():
    primes = positions()
    assert len(primes) == 313 and bisect_right(primes, 1 << 32) == 24
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        data, marks = sweep(folder, primes)
        prices(data, marks, primes)
        verify(folder, primes, marks)
    collision_probe(primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable census checks")
    main()
