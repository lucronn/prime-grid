"""Fixed 12-step prime prediction on the observed strip and two unused strip sets."""
from dataclasses import dataclass
from hashlib import sha256
from math import gcd, isqrt, prod, sqrt
from time import process_time

import numpy as np

from mersenne_grid_selection import REPORTS
from principal_mersenne_archives import FIRST, STOP, archive_hits, previous

WIDTH = 32_767
LAST = (WIDTH*WIDTH + 1)//2
ROWS = WIDTH//2  # y=0,...,16382. At all selected x the next row is negative.
ORIGIN = 19_640
SHIFT = 12
SPAN = 6
CUTOFF = 251
BLOCK = 256
HOLDOUT = 64
REMAINING = 7_321_880  # mersenne_grid_selection.md, final digest 45ee2c13...
BINS = np.arange(0, ROWS, BLOCK)


def small_primes(limit):
    flags = bytearray([1])*(limit + 1)
    for p in range(2, limit + 1):
        if flags[p]:
            if p*p <= limit:
                flags[p*p::p] = bytes((limit - p*p)//p + 1)
            yield p


PRIMES = tuple(small_primes(isqrt(LAST)))
INVERTIBLE = [(p, pow(WIDTH, -1, p)) for p in PRIMES if WIDTH % p]
SMALL = [(p, inverse) for p, inverse in INVERTIBLE if p <= CUTOFF]
LARGE = [(p, inverse) for p, inverse in INVERTIBLE if p > CUTOFF]


def same_geometry(left):
    """Preserve the six source residues mod 7 and avoid extra 31,151 gaps."""
    columns = range(left, left + SPAN)
    return all(gcd(LAST - x + d, 31*151) == 1 for x in columns for d in (0, SHIFT))


def translations(sign):
    selected = []
    for j in range(1, WIDTH):
        left = ORIGIN + sign*21*j
        if same_geometry(left):
            selected.append(left)
            if len(selected) == HOLDOUT:
                return selected
    raise AssertionError("Too few matching strips")


def strike(flags, x, primes):
    # N = LAST - x - WIDTH*y. All tested N exceed the largest trial prime.
    for p, inverse in primes:
        start = (LAST - x)*inverse % p
        flags[start::p] = 0


def wheel(x):
    assert LAST - x - WIDTH*ROWS < 0
    assert LAST - x - WIDTH*(ROWS - 1) > PRIMES[-1]
    if gcd(LAST - x, WIDTH) > 1:
        return np.zeros(ROWS, dtype=np.uint8)
    flags = np.ones(ROWS, dtype=np.uint8)
    strike(flags, x, SMALL)
    return flags


@dataclass
class Score:
    eligible: int = 0
    picks: int = 0
    positives: int = 0
    hits: int = 0
    expected: float = 0
    variance: float = 0

    def add(self, counts, selected, labels, hits):
        size = np.maximum(counts, 1)
        means = selected*labels/size
        variances = means*(size - selected)*(size - labels)/(size*np.maximum(size - 1, 1))
        self.eligible += int(counts.sum())
        self.picks += int(selected.sum())
        self.positives += int(labels.sum())
        self.hits += int(hits.sum())
        self.expected += float(means.sum())
        self.variance += float(variances.sum())

    def report(self, label):
        print(label, "eligible, picks, positives, hits", self.eligible, self.picks,
              self.positives, self.hits, "expected, SD, O/E, z",
              *(round(v, 6) for v in (self.expected, sqrt(self.variance),
                self.hits/self.expected, (self.hits - self.expected)/sqrt(self.variance))))


def blocks(flags):
    return np.add.reduceat(flags, BINS, dtype=np.int64)


def check_pairs(pairs):
    """Trial-divide each of the two integers in every reported screenshot match."""
    for x, y in pairs:
        n = LAST - x - WIDTH*y
        for value in (n, n + SHIFT):
            for p in PRIMES:
                if p*p > value:
                    break
                assert value % p, (x, y, value, p)


def literal_strip_bound(matches):
    """Count prime exponents in the actual six target columns, with a conservative lower bound."""
    candidates = {LAST - x - WIDTH*y + SHIFT for x, y in matches}
    exponents = {p for p in candidates if FIRST <= p <= STOP}
    earlier = set(previous()) | set(archive_hits()) | set(REPORTS)
    # Recheck known small-modulus exclusions only on this tiny subset.
    unmarked = [p for p in exponents - earlier
                if all(pow(2, p, 2*b*p + 1) != 1 for b in range(1, 20))]
    # The two sparse-word screens originally contributed 55 exclusions before
    # later overlap checks. Charging all of them here gives a safe lower bound.
    lower = len(unmarked) - 55
    assert (len(exponents), len(unmarked), lower) == (264, 230, 175)
    print("literal strip raw targets, after archives and known small tests,",
          "lower bound, lift ceiling", len(exponents), len(unmarked), lower, round(REMAINING/lower, 6))


def test(label, starts):
    raw = Score()
    adjusted = Score()
    prediction = sha256()
    matches = []
    sizes = blocks(np.ones(ROWS, dtype=np.uint8))
    for left in starts:
        for x in range(left, left + SPAN):
            source = wheel(x)
            target = wheel(x - SHIFT)
            eligible = source & target
            strike(source, x, LARGE)
            chosen = eligible & source
            # Record the opportunity mask and fixed picks before computing
            # the target's full primality label. Column order is deterministic.
            prediction.update(eligible)
            prediction.update(chosen)
            strike(target, x - SHIFT, LARGE)
            hits = source & target
            assert not np.any(hits & (1 - eligible))
            raw.add(sizes, blocks(source), blocks(target), blocks(hits))
            adjusted.add(blocks(eligible), blocks(chosen), blocks(eligible & target), blocks(hits))
            if label == "observed":
                matches.extend((x, int(y)) for y in np.flatnonzero(hits))
    print(label, "strip starts", starts[0], starts[-1], "prediction SHA-256", prediction.hexdigest())
    raw.report("raw")
    adjusted.report("both pass")
    if label == "observed":
        check_pairs(matches)
        visible = sorted((x, y) for x, y in matches if 10_362 <= y <= 10_410)
        assert len(matches) == 942
        assert visible == [(19640, 10362), (19640, 10372), (19641, 10401),
                           (19642, 10382), (19642, 10406)]
        print("observed window", visible)
        literal_strip_bound(matches)
    return adjusted


def exponent_bound():
    """Pigeonhole bound using only the size of the surviving Mersenne list."""
    first, last = FIRST, STOP
    total = pairs = 0
    chunk = 1 << 20
    guard = SHIFT//2
    odd_primes = [(p, (p + 1)//2) for p in PRIMES if p > 2 and p*p <= last]
    for start in range(first, last + 1, 2*chunk):
        low = start - SHIFT
        length = min(chunk, (last - start)//2 + 1)
        prime = np.ones(length + guard, dtype=bool)
        for p, inverse in odd_primes:
            prime[-low*inverse % p::p] = False
        total += int(prime[guard:].sum())
        exponents = start + 2*np.flatnonzero(prime[guard:] & prime[:-guard])
        # A smaller value is to the right. Exclude pairs crossing a row boundary.
        pairs += int(np.count_nonzero((LAST - exponents) % WIDTH < WIDTH - SHIFT))
    assert total == 8_287_943
    lower = pairs - (total - REMAINING)
    assert (pairs, lower) == (1_102_418, 136_355)
    print("raw exponents, eligible pairs, guaranteed survivors, lift ceiling",
          total, pairs, lower, round(REMAINING/lower, 6))


def main():
    start = process_time()
    assert same_geometry(ORIGIN)
    left, right = translations(-1), translations(1)
    columns = [x - d for first in [ORIGIN] + left + right
               for x in range(first, first + SPAN) for d in (0, SHIFT)]
    assert len(columns) == len(set(columns)) and min(columns) >= 0 and max(columns) < WIDTH
    test("observed", [ORIGIN])
    a = test("left", left)
    b = test("right", right)
    assert (a.hits, b.hits) == (58_262, 58_389)
    assert (a.eligible + b.eligible, a.picks + b.picks) == (422_825, 221_545)
    assert round(a.expected + b.expected, 5) == 116766.64516
    print("combined held-out hits, expected, O/E, z", a.hits + b.hits,
          round(a.expected + b.expected, 5),
          round((a.hits + b.hits)/(a.expected + b.expected), 7),
          round((a.hits + b.hits - a.expected - b.expected)/sqrt(a.variance + b.variance), 5))
    local = prod(p/(p - 1) if SHIFT % p == 0 else 1 - 1/(p - 1)**2 for p, _ in SMALL)
    print("CRT ratio through", CUTOFF, round(local, 8))
    exponent_bound()
    print("CPU seconds", round(process_time() - start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
