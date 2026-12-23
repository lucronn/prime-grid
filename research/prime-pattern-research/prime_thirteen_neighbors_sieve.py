"""Search for three-left three-right side primes by sieving the distance itself."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd, isqrt
from pathlib import Path
from statistics import median
from time import perf_counter, process_time

import numpy as np
from flint import fmpz

from prime_line_13 import GAP, START
from structure import primes_through

CENTERS = tuple(START+i*GAP for i in range(13))
CUTS = (13, 43, 97, 719)
DIVISORS = primes_through(CUTS[-1])


def candidates():
    # Each sign occurs on at least six rows, so an entire column divisible
    # by a small prime is impossible, even if the top entry equals that prime.
    wheel = [r for r in range(GAP) if gcd(START-r, GAP) == gcd(START+r, GAP) == 1]
    assert len(wheel) == 1485
    blocks = np.arange(0, START, GAP, dtype=np.int32)
    d = (blocks[:, None]+np.asarray(wheel, dtype=np.int32)).ravel()
    # D/2 is odd and the wheel admits only even distances. Remove the
    # multiples of D that land on another center, and the top value 1.
    return d[(d < START-1) & ((d % GAP != 0) | (d > 12*GAP))]


def scan(signs, wheel):
    layers = {13: wheel}
    d = wheel
    for q in DIVISORS[6:]:
        allowed = np.ones(q, dtype=bool)
        for p, sign in zip(CENTERS, signs, strict=True):
            allowed[-sign*p % q] = False
        keep = allowed[d % q]
        # The only shifted value small enough to equal q is the first left one.
        if signs[0] == -1:
            x = START-q
            if all((p+s*x) % q for p, s in zip(CENTERS[1:], signs[1:], strict=True)):
                keep |= d == x
        d = d[keep]
        if q in CUTS:
            layers[q] = d
    return layers


def direct_wheel():
    collisions = {i*r for i in range(1, 13) for r in (GAP, GAP//2)}
    assert START-1-len(collisions) == 14_933_604
    # Divisors through 13 see the same class in every row on a given
    # side. Choose two interior rows so neither side can equal the divisor.
    pieces = []
    for lo in range(1, START, 500_000):
        d = np.arange(lo, min(START, lo+500_000), dtype=np.int32)
        if lo <= max(collisions):
            d = d[~np.isin(d, list(collisions))]
        for q in DIVISORS[:6]:
            d = d[((CENTERS[1]-d) % q != 0) & ((CENTERS[1]+d) % q != 0)]
        pieces.append(d)
    return np.concatenate(pieces)


def replay(layers, signs, d):
    """Use actual values for all remaining rows, no residue-class lookup."""
    assert np.array_equal(d, layers[13])
    for q in DIVISORS[6:]:
        for p, s in zip(CENTERS, signs, strict=True):
            n = p+s*d
            d = d[(n == q) | (n % q != 0)]
        if q in CUTS:
            assert np.array_equal(d, layers[q])


def rotations():
    return [tuple(-1 if (i+phase) % 6 < 3 else 1 for i in range(13)) for phase in range(6)]


def separate():
    d = candidates()
    return [(signs, scan(signs, d)) for signs in rotations()]


def shared():
    """Bit j tells whether all required rows in rotation j can still be prime."""
    d = candidates()
    stages = [(signs, {13: d}) for signs in rotations()]
    left = [sum(1 << j for j, (signs, _) in enumerate(stages) if signs[i] < 0)
            for i in range(13)]
    masks = np.full(len(d), 63, dtype=np.uint8)
    for q in DIVISORS[6:]:
        allowed = np.full(q, 63, dtype=np.uint8)
        for i, p in enumerate(CENTERS):
            allowed[-p % q] &= left[i]
            if i:
                allowed[p % q] &= 63 ^ left[i]
        # Exempt the first left term equal to q, keeping every other restriction.
        exception = int(allowed[START % q])
        allowed[START % q] &= 63 ^ left[0]
        updates = allowed[d % q]
        x = START-q
        if len(d) and d[-1] >= x:
            j = int(np.searchsorted(d, x))
            if d[j] == x:
                updates[j] = exception
        masks &= updates
        if q in (23, 31, 43, 61, 97, 167, 331, 719):
            keep = masks != 0
            d, masks = d[keep], masks[keep]
        if q in CUTS:
            for phase, (_, layers) in enumerate(stages):
                layers[q] = d[(masks & (1 << phase)) != 0]
    return stages


def finish(stages):
    checks = extra = 0
    hits = []
    for phase, (signs, layers) in enumerate(stages):
        for d in layers[719].tolist():
            for p, s in zip(CENTERS, signs, strict=True):
                checks += 1
                if not fmpz(p+s*d).is_prime():
                    break
            else:
                double = [i+1 for i, (p, s) in enumerate(zip(CENTERS, signs, strict=True))
                          if fmpz(p-s*d).is_prime()]
                extra += 13
                hits.append((phase, d, double))
    return hits, checks, extra


def check(hits, stages, records):
    confirmed = []
    events = [tuple(map(int, row.split()[3:])) for row in records.read_text().splitlines()
              if row.startswith("E ")]
    assert len(events) == 159
    independent = separate()
    assert finish(stages) == finish(independent)
    wheel = direct_wheel()
    for phase, (signs, layers) in enumerate(stages):
        assert all(np.array_equal(layers[q], independent[phase][1][q]) for q in CUTS)
        replay(layers, signs, wheel)
        for d, l, r in events:
            if all((l if s < 0 else r) & (1 << i) for i, s in enumerate(signs)):
                confirmed.append((phase, d, [i+1 for i in range(13) if l & r & (1 << i)]))
    assert hits == sorted(confirmed)
    print("All four layers and the original hits match")


def proportions(stages):
    relevant = set()
    for a, b in combinations(CENTERS, 2):
        value = a+b
        for q in primes_through(isqrt(value)):
            if value % q == 0:
                relevant.add(q)
            while value % q == 0:
                value //= q
        if value > 1:
            relevant.add(value)
    gains = [Fraction(1)] * 3
    for q in sorted((relevant | set(CUTS)) - set(DIVISORS[:6])):
        good = []
        for signs, _ in stages:
            bad = {-s*p % q for s, p in zip(signs, CENTERS, strict=True)}
            # Count pairs with opposite signs independently. A residue
            # can occur at most twice, once per side.
            pairs = sum(signs[i] != signs[j] and (CENTERS[i]+CENTERS[j]) % q == 0
                        for i, j in combinations(range(13), 2))
            assert len(bad) == 13-pairs
            good.append(q-len(bad))
        assert good[:3] == good[3:]
        for phase in range(3):
            gains[phase] *= Fraction(good[phase], good[0])
        if q <= 43 or q in CUTS or q == max(relevant):
            print("Prime, counts, relative to phase 0", q, good[:3], list(map(float, gains)))
    print("Relative shares", [float(x/sum(gains)) for x in gains])


def dense_search():
    d_values = candidates()
    high = CENTERS[-1]+START-1
    odd = np.ones((high+1)//2, dtype=bool)
    odd[0] = False
    for p in primes_through(isqrt(high))[1:]:
        odd[p*p//2::p] = False
    hits = []
    for phase, signs in enumerate(rotations()):
        d = d_values
        for p, s in zip(CENTERS, signs, strict=True):
            d = d[odd[(p+s*d)//2]]
        for x in d.tolist():
            extra = [i+1 for i, (p, s) in enumerate(zip(CENTERS, signs, strict=True))
                     if odd[(p-s*x)//2]]
            hits.append((phase, x, extra))
    return hits


def benchmark():
    def by_distance():
        return finish(separate())[0]

    def by_mask():
        return finish(shared())[0]

    expected = by_distance()
    assert expected == dense_search() == by_mask()
    times = {dense_search: [], by_distance: [], by_mask: []}
    for order in permutations(times):
        for fn in order:
            cpu, wall = process_time(), perf_counter()
            results = fn()
            times[fn].append((process_time()-cpu, perf_counter()-wall))
            assert results == expected
    for fn, pairs in times.items():
        print(fn.__name__, pairs, "medians", list(map(median, zip(*pairs))))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--check", type=Path, help="replay and compare with the full viewer census")
    cli.add_argument("--benchmark", action="store_true")
    args = cli.parse_args()
    start = process_time()
    stages = shared()
    hits, checks, extra = finish(stages)
    print("Search CPU", process_time()-start)
    for phase, (_, layers) in enumerate(stages):
        print("Phase, survivors", phase, [len(layers[q]) for q in CUTS])
    print("Phase and distance counts", [sum(len(layers[q]) for _, layers in stages) for q in CUTS])
    print("Exact tests, opposite checks, hits", checks, extra, hits)
    if args.check:
        check(hits, stages, args.check)
        proportions(stages)
    if args.benchmark:
        benchmark()
