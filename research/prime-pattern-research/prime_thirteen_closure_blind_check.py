"""Independent residue sieve for blind translations of the eight outside clues."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import isqrt

from flint import fmpz
import numpy as np


N = 536_838_145
D = 30_030
LIMIT = 719
SMALL = tuple(n for n in range(2, LIMIT+1)
              if all(n % p for p in range(2, isqrt(n)+1)))
CLUES = (-8*D, -6, 6, 4*D-6, 8*D+6, 12*D-6, 12*D+6, 24*D)
CENTERS = tuple(i*D for i in range(13))
ENDPOINTS = {-8*D, *CENTERS, 24*D}
# A is odd, so exactly the even offset averages can be odd after translation.
BLOCKED = sorted({(a+b)//2 for a, b in combinations(ENDPOINTS, 2)
                  if (a+b) % 4 == 0} - ENDPOINTS)


def prime(n):
    return bool(fmpz(n).is_prime())


def survives(n):
    return n > 1 and all(n == p or n % p for p in SMALL)


def build_wheel():
    """Use x = A-8D as origin. Exclude all eight translated residues together."""
    period = 1
    residues = np.array([0], dtype=np.uint32)
    remaining = []
    for p in SMALL:
        allowed = np.ones(p, dtype=bool)
        for offset in CLUES:
            allowed[(-8*D-offset) % p] = False
        if p <= 19:
            bases = period*np.arange(p, dtype=np.uint32)
            lifts = (bases[:, None] + residues).ravel()
            residues = lifts[allowed[lifts % p]]
            period *= p
        else:
            remaining.append((p, allowed))
    assert period == 9_699_690 and np.all(residues[1:] > residues[:-1])
    return period, residues, remaining


def placements(low, high, wheel):
    """Yield A in increasing order, keeping both extremes inside [low, high]."""
    last = high-32*D
    # The smallest clue can equal a sieving prime in the first panel.
    for x in range(low, min(last, LIMIT)+1):
        a = x+8*D
        if all(survives(a+offset) for offset in CLUES):
            yield a
    first = max(low, LIMIT+1)
    period, residues, remaining = wheel
    for base in range(first-first % period, last+1, period):
        start = max(0, first-base)
        stop = min(period, last+1-base)
        lo, hi = np.searchsorted(residues, [start, stop])
        live = residues[lo:hi]
        # Only the relative coordinates fit uint32 in the upper panels.
        for p, allowed in remaining:
            live = live[allowed[(live + base % p) % p]]
        for delta in live:
            yield base+int(delta)+8*D


def panel(index, wheel):
    low, high = index*N+1, (index+1)*N
    screened = Counter()
    occurrences = Counter()
    primes = Counter()
    hits = []
    previous = 0
    for a in placements(low, high, wheel):
        assert previous < a and low <= a-8*D and a+24*D <= high
        previous = a
        clues = [a+offset for offset in CLUES]
        assert all(map(survives, clues))
        matched = all(map(prime, clues))
        centers = [a+offset for offset in CENTERS if survives(a+offset)]
        count = sum(map(prime, centers))
        screened[matched] += 1
        occurrences[matched] += len(centers)
        primes[matched] += count
        if matched:
            assert count == sum(prime(a+offset) for offset in CENTERS)
            blocked = not any(prime(a+offset) for offset in BLOCKED)
            hits.append((a, count, blocked))

    print("Panel", low, high)
    for matched in (False, True):
        print("Eight prime clues, placements, surviving centers, prime centers",
              matched, screened[matched], occurrences[matched], primes[matched])
    print("All matches", sorted(Counter(k for _, k, _ in hits).items()))
    print("All ten blocked", sorted(Counter(k for _, k, b in hits if b).items()))
    print("First zero", next((h for h in hits if not h[1]), None))
    print("First zero with all ten blocked", next((h for h in hits if not h[1] and h[2]), None))
    print("SHA-256", sha256(repr(sorted(hits)).encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert len(BLOCKED) == 10
    wheel = build_wheel()
    for index in (0, 17, 18):
        panel(index, wheel)
