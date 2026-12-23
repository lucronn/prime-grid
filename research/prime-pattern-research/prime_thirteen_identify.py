"""How many positive prime marks uniquely locate the original grid square?"""

from collections import Counter
from itertools import product
from math import gcd
from time import process_time

import numpy as np
from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen import GAP, RESIDUES, SIZE, START, prime_grid
from structure import primes_through


LAST = SIZE - 12 * GAP - 6
CENTER = [(r, 0) for r in range(13)]
SIDE = [(r, x) for r in range(13) for x in range(-6, 7)
        if x and is_prime(START + r * GAP + x)]
ORIENTATIONS = list(product((1, -1), repeat=2))
SIGNATURE = {(0, -6), (0, 6), (1, 4), (3, 4), (7, -2),
             (7, 4), (8, 4), (8, 6), (11, 4), (12, 6)}
REPEAT = 554_155_705


def offsets(sites, dx=1, dy=1):
    return [(r if dy == 1 else 12-r) * GAP + dx*x for r, x in sites]


def decode(mask, sites):
    return [(r+1, x) for bit, (r, x) in enumerate(sites) if mask >> bit & 1]


def odd_blocks():
    """Restore odd pixels including the five small primes absent from the bitmap."""
    base, raw = prime_grid(1, SIZE)
    assert base == 0
    block = 64
    for row in range(0, len(raw), block):
        first = 7 + row*GAP
        if first > LAST:
            break
        size = min(block * (GAP//2), (LAST-first)//2 + 1)
        packed = raw[row:row+block+13]
        odd = np.zeros((len(packed), GAP//2), dtype=np.uint8)
        odd[:, RESIDUES//2] = np.unpackbits(packed, axis=1, bitorder="little")
        if row == 0:
            odd[0, [1, 2, 3, 5, 6]] = 1
        yield first, size, odd.ravel()


def matches(odd, size, displacements):
    # odd[0] represents first-6. The saved marks all have even displacements.
    flags = np.zeros(size, dtype=np.uint32)
    for bit, delta in enumerate(displacements):
        assert delta % 2 == 0
        start = (6+delta)//2
        flags |= np.left_shift(odd[start:start+size], bit, dtype=np.uint32)
    return flags


def census():
    """Record exact incidence masks, then count every subset by summation."""
    assert len(SIDE) == 22
    line = np.zeros(1 << 13, dtype=np.uint32)
    fixed = np.zeros(1 << 22, dtype=np.uint32)
    flipped = np.zeros_like(fixed)
    # An even a has at most one marked prime, 2 at a=8 in the first row.
    even = (LAST-7)//2
    line[0] = even
    for dx, dy in ORIENTATIONS:
        hist = fixed if dx == dy == 1 else flipped
        hist[0] += even-1
        hist[1 << offsets(SIDE, dx, dy).index(-6)] += 1
    leaders = []
    for first, size, odd in odd_blocks():
        centers = matches(odd, size, offsets(CENTER))
        line += np.bincount(centers, minlength=len(line)).astype(np.uint32)
        for dx, dy in ORIENTATIONS:
            mask = matches(odd, size, offsets(SIDE, dx, dy))
            hist = fixed if dx == dy == 1 else flipped
            np.add.at(hist, mask.astype(np.intp), np.uint32(1))
            score = np.bitwise_count(mask)
            for j in np.flatnonzero(score >= 17):
                a = first + 2*int(j)
                center_hits = int(centers[j]).bit_count()
                assert center_hits == sum(is_prime(a+t) for t in offsets(CENTER))
                assert score[j] == sum(is_prime(a+t) for t in offsets(SIDE, dx, dy))
                leaders.append((int(score[j]), a, dx, dy, center_hits, gcd(a, GAP)))
    assert fixed.sum() == line.sum() == LAST-6 and flipped.sum() == 3*(LAST-6)
    print("Side score, start, signs, center hits, gcd", sorted(
        (v for v in leaders if v[0] >= 18), reverse=True))
    assert sorted((a, n) for hits, a, dx, dy, n, _ in leaders
                  if dx == dy == 1 and hits == 18) == [(524935, 0), (4520605, 0)]
    assert Counter(hits for hits, *_ in leaders) == {17: 38, 18: 6, 22: 1}
    assert fixed[-1] == line[-1] == 1
    return line, fixed, flipped


def subsets(hist, sites, label):
    """After processing a bit, an omitted mark can be present or absent."""
    counts = hist.copy()
    weights = np.bitwise_count(np.arange(len(hist), dtype=np.uint32))
    print(label, "overlap counts", np.bincount(weights, weights=hist).astype(int))
    for i in range(len(sites)):
        paired = counts.reshape(-1, 2, 1 << i)
        paired[:, 0] += paired[:, 1]
    assert counts[0] == hist.sum()
    smallest = int(weights[counts == 1].min())
    examples = np.flatnonzero((counts == 1) & (weights == smallest))
    previous = counts[weights == smallest-1]
    print(label, "previous minimum, multiplicity", previous.min(), (previous == previous.min()).sum())
    print(label, "minimum, multiplicity, example", smallest, len(examples),
          decode(int(examples[0]), sites))
    if sites == SIDE:
        corners = sum(1 << i for i, (r, x) in enumerate(sites) if abs(x) == 6 and r in (0, 12))
        print(label, "corner matches", counts[corners])
    return examples


def periodic_copies(sites, limit):
    """Check all translations through limit by repeating admissible residues."""
    shifts = offsets(sites)
    residues = np.array([a for a in range(GAP)
                         if all(gcd(a+s, GAP) == 1 for s in shifts)], dtype=np.int64)
    assert {x for r, x in sites} == {x for r, x in SIDE} == {-6, -2, 4, 6}
    assert Counter(map(int, residues % 5)) == {0: 189, 3: 189}
    assert (np.gcd(residues, GAP) == 1).sum() == 96
    # Increase the period to skip divisors 17 and 19 before building each block.
    period = GAP
    filters = []
    for p in primes_through(719):
        if GAP % p == 0:
            continue
        keep = np.ones(p, dtype=bool)
        keep[(-np.array(shifts)) % p] = False
        if p <= 19:
            same = (residues + period*np.arange(p)[:, None]).ravel()
            residues = same[keep[same % p]]
            period *= p
        else:
            filters.append(keep)
    hits = []
    batch = 12
    span = batch * period
    for base in range(((LAST+1)//span)*span, limit+1, span):
        values = (base + residues + period*np.arange(batch)[:, None]).ravel()
        values = values[(values > LAST) & (values <= limit)]
        for keep in filters:
            values = values[keep[values % len(keep)]]
        for a in map(int, values):
            if all(is_prime(a+s) for s in shifts):
                assert all(fmpz(a+s).is_prime() for s in shifts)
                hits.append(a)
    assert hits == sorted(set(hits))
    counts = {}
    extra = Counter()
    for a in hits:
        centers = [a+r*GAP for r in range(13)]
        actual = [bool(fmpz(n).is_prime()) for n in centers]
        assert actual == [bool(is_prime(n)) for n in centers]
        counts[a] = sum(actual)
        if is_prime(a+6*GAP+4):
            extra[sum(actual)] += 1
    assert hits[0] == REPEAT
    assert Counter(counts.values()) == {0: 128, 1: 7, 2: 14, 3: 7, 4: 7, 5: 2, 6: 3, 7: 1}
    print("First repeats by old endpoint", [(a, counts[a]) for a in hits if a <= LAST+2*SIZE])
    print("Repeat count, center histogram, centers blocked by step", len(hits),
          sorted(Counter(counts.values()).items()), sum(gcd(a, GAP) > 1 for a in hits))
    print("First repeat and most central primes", hits[0], max(counts, key=counts.get))
    print("First center modulo 5", Counter(a % 5 for a in hits))
    print("Ten marks plus row 7 offset +4", extra.total(), sorted(extra.items()))


def main():
    begin = process_time()
    line, fixed, flipped = census()
    assert list(subsets(line, CENTER, "Center")) == [8191]
    signature, = subsets(fixed, SIDE, "Neighbors")
    reflected = subsets(fixed + flipped, SIDE, "All four orientations")
    assert len(reflected) == 5267 and int(reflected[0]).bit_count() == 12
    selected = [site for bit, site in enumerate(SIDE) if int(signature) >> bit & 1]
    assert set(selected) == SIGNATURE
    after = process_time()
    print("Grid CPU seconds", after-begin)
    periodic_copies(selected, 100_000_000_000)
    print("Repeat search CPU seconds", process_time()-after)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
