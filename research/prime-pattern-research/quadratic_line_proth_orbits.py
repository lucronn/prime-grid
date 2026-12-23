"""Reverse the dyadic Proth fold, retaining at most one partner per coordinate."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import isqrt
from time import process_time

import numpy as np

from cycle_bit import SQUARE_SECONDS
from quadratic_line_cartier import prime_counts
from quadratic_line_proth_fold import K_BITS, W, roots, slopes
from quadratic_section import solve_h
from structure import primes_through


def root_pair(x, width):
    # y = 1 + 4h, so y² = 1 + 8(h + 2h²).
    target = (1+5*width-x*x)//8
    assert target % 8 == 1
    y = 1+4*solve_h(0, 2, (target-1)//8, width//8)
    s = min(y, width//2-y)
    assert 0 < s < width//4 and s*s % width == target % width
    return s, width//2-s


def allowed(p):
    sign = 1 if p % 4 == 1 else -1
    return p*((p-sign-2)//2)+2


def wheel_controls():
    stats = Counter()
    for p in primes_through(127):
        if p % 8 not in (1, 7):
            continue
        values = np.arange(p*p, dtype=np.int64)**2 % (p*p)
        support = np.zeros(p*p, dtype=bool)
        support[8*values % (p*p)] = True
        for a in range(1, p):
            count = np.count_nonzero(support[(a*a-values) % (p*p)])
            assert count == allowed(p)
            stats["unit counts"] += 1
        assert p*p < 4*allowed(p) < 2*p*p
    modulus = (7*17)**2
    squares = {8*y*y % modulus for y in range(modulus)}
    for a in (1, 2, 11):
        hits = sum((a*a-x*x) % modulus in squares for r in (21, 75)
                   for x in range(r, 96*modulus, 96))
        assert hits == 2*allowed(7)*allowed(17)
        stats["joint periods"] += 1
    for x in range(4):
        for s in range(7):
            assert not all((x*x+8*y*y-1) % 7 == 0 for y in (s, 1-s))
            stats["reflection checks"] += 1
    print("Wheel", dict(stats))


def direct(n):
    """Independent exact positive count using a bounded floating square-root proposal."""
    assert 0 < n < 2**40
    y = np.arange(1, isqrt((n-1)//8)+1, 2, dtype=np.int64)
    values = n-8*y*y
    x = np.rint(np.sqrt(values)).astype(np.int64)
    return {(int(x[j]), int(y[j])) for j in np.flatnonzero(x*x == values)}


def reverse(k, wheel, stats):
    width = 2*4**k
    a = width-1
    square = wheel*wheel
    support = {8*y*y % square for y in range(square)}
    table = defaultdict(set)
    candidates = set()
    for residue in (21, 75):
        for x in range(residue, a, 96):
            stats["x before wheel"] += 1
            if (a*a-x*x) % square not in support:
                continue
            stats["canonical roots"] += 1
            row = []
            for y in root_pair(x, width):
                norm = x*x+8*y*y
                assert (norm-1) % (8*width) == 5*width
                if norm >= a*a or (norm-a*a) % square or y % 9 not in (4, 5):
                    continue
                assert norm % 9 == 2 and x in roots(y, width)
                row.append(y)
                candidates.add((x, y))
                table[(norm-1)//width].add((x, y))
            if wheel == 7:
                assert len(row) <= 1
            stats["double rows"] += len(row) == 2
    assert len({y for _, y in candidates}) == len(candidates)
    if k <= 6:
        original = set()
        for y in range(1, width, 2):
            lifted = []
            for x in roots(y, width):
                norm = x*x+8*y*y
                stats["old box"] += 1
                if (norm-1) % (8*width) != 5*width:
                    stats["removed by lift"] += 1
                    continue
                lifted.append(x)
                if norm < a*a and norm % 9 == 2 and (norm-a*a) % square == 0:
                    original.add((x, y))
            assert len(lifted) <= 1
        assert original == candidates
    stats["oriented pairs"] += len(candidates)
    return table


def lines():
    totals = Counter()
    for k in (3, 6, 9):
        width = 2*4**k
        for wheel in (1, 7):
            stats = Counter()
            table = reverse(k, wheel, stats)
            for t in slopes(k, wheel):
                high = width-2-(wheel*t)**2
                truth = direct(1+width*high)
                assert table[high] == truth
                stats["labels"] += 1
                stats["truth pairs"] += len(truth)
                for lower in (False, True):
                    restricted = sum((y < width//4) == lower for _, y in truth)
                    stats["wrong fixed lower" if lower else "wrong fixed upper"] += (
                        restricted % 2 != len(truth) % 2)
            print("Line", k, wheel, dict(stats))
            totals.update(stats)
    assert all(totals[name] for name in ("double rows", "removed by lift",
                                         "wrong fixed lower", "wrong fixed upper"))
    print("Total", dict(totals))


def target():
    table = prime_counts(20)[2**20]
    count = table[0]+table[3]
    bits = 2*K_BITS+1
    assert K_BITS % 3 == 0 and 40*count+7 < bits-2
    assert 4*5*6 > 2**6
    print("Split primes, reverse roots lower and upper exponents, years lower",
          count, bits-count-61, bits-count-4, bits-count-61-67)
    for extra in (Q(), SQUARE_SECONDS):
        proof = (4*K_BITS-1)*SQUARE_SECONDS+2*K_BITS*extra
        remaining = 290*86400-2*proof-Q(W, 1000)
        print("Proof and remaining days per call", float(proof/86400),
              float(remaining/(23*86400)))


if __name__ == "__main__":
    start = process_time()
    wheel_controls()
    lines()
    target()
    print("Process seconds", process_time()-start)
