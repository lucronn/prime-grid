"""Check the four known records and look for two parallel columns eight rows high."""

from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import ctx, fmpz

from prime_thirteen_pairs import GAP, GAPS, SIZE, overlap_weight
from prime_thirteen_extend import starts, verify
from structure import primes_through, strong_prime_check

CUT = 719
NEW = 5 * SIZE + 1
BOUND = 100_000_000_000
LIMIT = 10 * BOUND
RECORDS = {13: 14_933_623, 14: 834_172_298_383,
           15: 894_476_585_908_771, 16: 1_275_290_173_428_391}


def trial_table(end):
    """Odd primes through sqrt(end), with index j representing 2j+1."""
    flags = np.ones((isqrt(end) + 1) // 2, dtype=bool)
    flags[0] = False
    for p in range(3, isqrt(isqrt(end)) + 1, 2):
        if flags[p // 2]:
            flags[p*p // 2::p] = False
    return 2 * np.flatnonzero(flags) + 1


def records():
    primes = trial_table(max(RECORDS.values()) + 16 * GAP + 6)
    for h, first in RECORDS.items():
        table = primes[:np.searchsorted(primes, isqrt(first + h * GAP), side="right")]
        centers = [first + i * GAP for i in range(h)]
        assert all(fmpz(n).is_prime() and np.all(n % table) for n in centers)
        neighbors = []
        for n in (first - GAP, first + h * GAP):
            p = int(table[np.flatnonzero(n % table == 0)[0]])
            assert p < n and n % p == 0
            neighbors.append(p)
        side = [sum(fmpz(n + x).is_prime() for n in centers) for x in (-6, -4, -2, 2, 4, 6)]
        print("Record", h, first, centers[-1], "neighbor divisors", neighbors, "side", side)
    # Any line of 17 at this spacing has a multiple of 17. If that term is
    # 17 itself it must be first, and 17+4*30030 is a proper multiple of 19.
    assert GAP % 17 and (17 + 4 * GAP) % 19 == 0


def ranking(height, full):
    started = perf_counter()
    scores = {}
    for gap in GAPS:
        if full:
            scores[gap] = overlap_weight(height, gap)
        else:
            scores[gap] = prod(p - len({0, gap % p}) for p in primes_through(13))
    best = sorted(GAPS, key=lambda g: (-scores[g], g))[:2]
    elapsed = perf_counter() - started
    shares = [round(float(Fraction(x, sum(scores.values()))), 6) for x in scores.values()]
    print("Overlap" if full else "Wheel", height, shares, best, elapsed)
    return best, elapsed


def all_prime(start, height, gap):
    return all(fmpz(start + GAP * i + x).is_prime() for i in range(height) for x in (0, gap))


def scan(binary, height, gap, low, high):
    begin = perf_counter()
    raw = run([binary, str(height), str(gap), str(max(CUT+1, low)), str(high)],
              timeout=75, check=True, stdout=PIPE)
    candidates = np.frombuffer(raw.stdout, dtype=np.uint64)
    hits = [int(n) for n in candidates if all_prime(int(n), height, gap)]
    if low <= CUT:
        hits.extend(n for n in primes_through(CUT) if n >= low and all_prime(n, height, gap))
    hits.sort()
    elapsed = perf_counter() - begin
    assert len(np.unique(candidates)) == len(candidates)
    assert all(low <= n <= high for n in hits)
    for n in hits:
        assert all(strong_prime_check(n + GAP * i + x) for i in range(height) for x in (0, gap))
    print(height, gap, low, high, "screened", len(candidates), "hits", hits,
          "seconds", round(elapsed, 5))
    return hits, elapsed


def compare(binary, earlier, low, high):
    wheel, full = ranking(7, False), ranking(7, True)
    later, seconds = {}, {}
    for gap in GAPS:
        later[gap], seconds[gap] = scan(binary, 7, gap, low, high)
        earlier[gap].extend(later[gap])
    for gaps, setup in (wheel, full):
        count = sum(len(later[g]) for g in gaps)
        duration = setup + sum(seconds[g] for g in gaps)
        runs = sum(n - GAP not in earlier[g] for g in gaps for n in later[g])
        print("New top two, windows, runs, seconds, per second", gaps, count, runs,
              duration, count / duration)


def census(binary):
    seven = {g: scan(binary, 7, g, 1, NEW-1)[0] for g in GAPS}
    assert 13_064_633 in seven[8] and 2_476_305_439 in seven[10]
    compare(binary, seven, NEW, BOUND)
    compare(binary, seven, BOUND+1, LIMIT)
    ranking(8, True)
    for g in GAPS:
        hits, _ = scan(binary, 8, g, 1, LIMIT)
        assert hits == [n for n in seven[g] if all_prime(n + 7 * GAP, 1, g)]
        for n in seven[g]:
            if n - GAP in seven[g]:
                continue
            assert not all_prime(n - GAP, 1, g)
            height = 7
            while all_prime(n + height * GAP, 1, g):
                height += 1
            consecutive = sum(not any(fmpz(n + i*GAP + x).is_prime() for x in range(2, g, 2))
                              for i in range(height))
            print("Run", n, g, height, "consecutive", consecutive, "mod 2730", n % 2730)

    eligible = [r for r in range(GAP) if gcd(r * (r + 8), GAP) == 1]
    forced = [r for r in eligible if all(gcd(r + x, GAP) > 1 for x in (2, 4, 6))]
    print("Eligible, forced, matching modulo 2730", len(eligible), len(forced),
          [r for r in forced if r % 2730 == 13_064_633 % 2730])


def lines(binary):
    end = LIMIT + 12 * GAP
    runs = starts(binary, 13, False, end)
    assert runs == starts(binary, 13, True, end)
    verify(runs, 13)
    for n in runs:
        side = sum(fmpz(n + i * GAP + x).is_prime()
                   for i in range(13) for x in (-6, -4, -2, 2, 4, 6))
        print("Line", n, "total", 13 + side)


def main():
    ctx.threads = 1
    records()
    with TemporaryDirectory() as tmp:
        for driver, name in ((census, "prime_thirteen_records"), (lines, "prime_thirteen_extend")):
            binary = Path(tmp) / name
            run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                 Path(__file__).with_name(name + ".cpp"), "-o", binary], check=True, timeout=25)
            driver(binary)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
