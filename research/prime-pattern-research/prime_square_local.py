"""Conditional reference counts for the 13-by-13 square at step 30,030."""

from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, isqrt, sqrt
from pathlib import Path


START = 14_933_623
STEP = 30_030
ROWS = range(13)
LOW = START - 6
HIGH = START + 12 * STEP + 6
CUT = 719
FIRST_PRIMES = (17, 19, 23)
SIDE = [(row, offset) for row in ROWS for offset in range(-6, 7)
        if offset and gcd(START + offset, STEP) == 1]


def census_centers():
    """Condition on each distinct known prime in the band exactly once."""
    centers = set()
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as source:
        for run in DictReader(source):
            first, step = int(run["first"]), int(run["step"])
            for row in range(int(run["length"])):
                value = first + row * step
                if LOW <= value <= HIGH:
                    centers.add(value)
    assert len(centers) == 17
    assert all(START + row * STEP in centers for row in ROWS)
    return centers


def hypergeometric_tail(population, primes, draws, observed):
    """One-sided probability under uniform prime labels among eligible sites."""
    favorable = sum(comb(primes, hits) * comb(population - primes, draws - hits)
                    for hits in range(observed, draws + 1))
    return Fraction(favorable, comb(population, draws))


def local_counts(primes):
    centers = census_centers()
    values = [START + row * STEP + offset for row, offset in SIDE]
    assert len(set(values)) == 52 and centers.isdisjoint(values)
    live = bytearray([1]) * (HIGH - LOW + 1)
    screens = {}
    for p in primes:
        start = (-LOW) % p
        live[start::p] = bytes(1 + (len(live) - 1 - start) // p)
        if p in (13, CUT):
            eligible = [n for n in values if live[n - LOW]]
            screens[p] = sum(live) - len(centers), eligible
    assert all(live[n - LOW] for n in centers)
    successes = sum(live) - len(centers)
    observed = sum(live[n - LOW] for n in values)
    assert (successes, observed) == (21_778, 22)
    print("Band", LOW, HIGH, "primes", sum(live), "fixed centers", len(centers))
    for cut, (population, eligible) in screens.items():
        draws = len(eligible)
        mean = draws * successes / population
        tail = hypergeometric_tail(population, successes, draws, observed)
        print(f"Cut {cut}  N={population} K={successes} n={draws} observed={observed} "
              f"mean={mean:.9f} one-sided P={float(tail):.12f}")
    remaining = [n for n in screens[CUT][1] if not live[n - LOW]]
    factors = [next(p for p in primes if n % p == 0) for n in remaining]
    assert sorted(factors) == [1493, 1987, 2269, 2971]
    print("Composite survivors and least factors", list(zip(remaining, factors, strict=True)))


def forbidden_starts(p):
    return {(-row * STEP) % p for row in ROWS}


def admissible_limits(primes):
    """Count unavoidable losses and verify matching locally admissible masks."""
    cells = set(SIDE) | {(r, 0) for r in ROWS}
    def shifted(cell):
        row, column = cell
        return row * STEP + column

    forbidden = {
        p: [{cell for cell in cells if (shifted(cell) + a) % p == 0} for a in range(p)]
        for p in (17, 19)
    }
    losses = Counter(len(a | b) for a in forbidden[17] for b in forbidden[19])
    assert min(losses) == 5
    examples = {
        60: {(7, -6), (10, -2), (2, 0), (6, 0), (10, 4)},
        58: {(3, -6), (7, -6), (11, -2), (6, 4), (10, 4), (2, 6), (10, 6)}
    }
    for count, removed in examples.items():
        remaining = cells - removed
        assert len(remaining) == count
        assert count != 58 or all((row, 0) in remaining for row in ROWS)
        for p in primes:
            if p > count:
                break
            assert len({shifted(cell) % p for cell in remaining}) < p
    def trial(n):
        return n > 1 and all(n % p for p in primes if p*p <= n)

    edge = max(sum(trial(a + r*STEP + x) for r in ROWS for x in range(13))
               for a in range(1,24))
    assert edge < 58
    print("Unrestricted minimum losses through 19", min(losses), "pairs", losses[5],
          "edge maximum", edge, "admissible shapes", list(examples))


def first_three():
    """Enumerate start residues that preserve the centers, allowing overlapping hits."""
    choices = [sorted(set(range(p)) - forbidden_starts(p)) for p in FIRST_PRIMES]
    saved = tuple(START % p for p in FIRST_PRIMES)
    histogram = Counter()
    print("Seven-hit cases, collisions at (zero-based row, signed column)")
    for residues in product(*choices):
        hits = defaultdict(list)
        for p, residue in zip(FIRST_PRIMES, residues, strict=True):
            for row, offset in SIDE:
                if (residue + row * STEP + offset) % p == 0:
                    hits[row, offset].append(p)
        histogram[len(hits)] += 1
        collisions = {cell: ps for cell, ps in hits.items() if len(ps) > 1}
        if residues == saved:
            assert len(hits) == 7
            assert collisions == {(2, -6): [17, 23], (5, 4): [17, 19]}
            print("Saved collision values", [START + row * STEP + offset
                                             for row, offset in collisions])
        if len(hits) == 7:
            print("Saved" if residues == saved else "Other", residues, collisions)
    assert histogram == {7: 4, 8: 26, 9: 76, 10: 77, 11: 57}
    print("Distinct blocked side sites, frequencies", dict(sorted(histogram.items())))
    print("Minimum hits", min(histogram), "attained by", histogram[min(histogram)],
          "of", histogram.total(), "residue triples")
    survivors = [len(SIDE) - hits for hits in histogram.elements()]
    mean = Fraction(sum(survivors), len(survivors))
    return mean, sum((x - mean) ** 2 for x in survivors) / len(survivors)


def residue_moments(primes, check):
    """Count survival under independent, uniform permitted start residues per prime."""
    offsets = [row * STEP + offset for row, offset in SIDE]
    pairs = list(combinations(range(len(offsets)), 2))
    single = [1] * len(offsets)
    joint = [1] * len(pairs)
    cases = 1
    for p in primes:
        if not 13 < p <= CUT:
            continue
        forbidden = forbidden_starts(p)
        choices = p - len(forbidden)
        assert choices == p - 13
        cases *= choices
        residues = [(-offset) % p for offset in offsets]
        for i, residue in enumerate(residues):
            single[i] *= choices - int(residue not in forbidden)
        for j, (a, b) in enumerate(pairs):
            # A common residue blocks both pixels on the same draw.
            joint[j] *= choices - len({residues[a], residues[b]} - forbidden)
        if p in (17, 23, CUT):
            mean = Fraction(sum(single), cases)
            second = Fraction(sum(single) + 2 * sum(joint), cases)
            variance = second - mean ** 2
            if p == 17:
                assert mean == 48 and variance == 0
            if p == 23:
                assert (mean, variance) == check
            print(f"Through {p}  expected survivors={float(mean):.9f} SD={sqrt(variance):.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    primes = [n for n in range(2, isqrt(HIGH) + 1)
              if all(n % d for d in range(2, isqrt(n) + 1))]
    local_counts(primes)
    admissible_limits(primes)
    residue_moments(primes, first_three())
