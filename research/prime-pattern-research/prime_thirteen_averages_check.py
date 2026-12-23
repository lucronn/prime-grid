"""Independent check of prime rectangles covering the thirteen saved midpoints."""

from collections import Counter
from itertools import combinations
from math import isqrt

import numpy as np

from prime_thirteen_queens import prime_row
from prime_thirteen_slopes_check import START, STEP, census
from structure import primes_through


TARGET = frozenset(range(13))
LIMITS = {(2, 7): 182_466, (3, 5): 121_944, (4, 4): 121_944}


def layouts(m, n):
    """Normalize the first set to start at zero in units of twice the step.

    At most mn-13 pairs can miss the line, strictly fewer than m or n.
    Any two entries on one side therefore share a valid opposite entry.
    Their difference is a multiple of 2D and at most 24D in magnitude.
    """
    found = set()
    for extra in combinations(range(1, 13), m-1):
        offsets = (0, *extra)

        def complete(partners, missing):
            if not missing:
                # Even one fewer partner supplies fewer than 13 pairs.
                assert len(partners) == n
                found.add((offsets, tuple(sorted(partners))))
                return
            if len(missing) > m*(n-len(partners)):
                return
            first = min(missing)
            for i in offsets:
                j = first-i
                assert j not in partners
                complete((*partners, j), missing - {t+j for t in offsets})

        complete((), TARGET)
    assert all(y[-1]-y[0] <= 12 for _, y in found)
    return sorted(found)


def full(x, y):
    return min(y) == 0 and max(x)+max(y) == 12


def shifted(mask, offset):
    return mask >> offset if offset >= 0 else mask << -offset


def masks(radius):
    """Sieve one interval of odd numbers, omit the originals and pack both ways."""
    start = START-radius
    stop = START+12*STEP+radius
    assert start % 2 == stop % 2 == 1 and start > isqrt(stop)
    flags = bytearray([1]) * ((stop-start)//2+1)
    for p in primes_through(isqrt(stop))[1:]:
        j = -start*pow(2, -1, p) % p
        flags[j::p] = bytes(1+(len(flags)-1-j)//p)
    for i in TARGET:
        pos = (radius+i*STEP)//2
        assert flags[pos]
        flags[pos] = 0
    odd = np.frombuffer(flags, dtype=np.uint8)
    forward = int.from_bytes(np.packbits(odd, bitorder="little"), "little")
    reverse = int.from_bytes(np.packbits(odd[::-1], bitorder="little"), "little")
    # Bit b tests the first prime q = start+2b. For each partner
    # 2A-q+2Dj the reversed sieve index is b+(6-j)D.
    left = {i: shifted(forward, i*STEP) for i in TARGET}
    right = {j: shifted(reverse, (6-j)*STEP) for j in range(-12, 13)}
    return left, right


def check(a, d, u, v):
    centers = {a+i*d for i in TARGET}
    assert len(set(u+v) | centers) == 13+len(u)+len(v)
    for p in centers.union(u, v):
        assert p > 1 and all(p % divisor for divisor in range(2, isqrt(p)+1))
    sums = {p+q for p in u for q in v}
    assert {2*p for p in centers} <= sums
    return len(sums) == 13


def saved(shape, patterns, left, right):
    radius = LIMITS[shape]
    solutions = {}
    for x, y in patterns:
        bits = left[0]
        for i in x[1:]:
            bits &= left[i]
        for j in y:
            bits &= right[j]
        while bits:
            bit = bits & -bits
            bits -= bit
            q = START-radius + 2*(bit.bit_length()-1)
            u = tuple(q+2*STEP*i for i in x)
            v = tuple(2*START-q+2*STEP*j for j in y)
            if set(u).intersection(v):
                continue
            if shape == (4, 4) and u > v:
                continue
            assert (u, v) not in solutions
            r = max(START-min(u+v), max(u+v)-START-12*STEP)
            assert r <= radius
            solutions[u, v] = r, full(x, y)
    for exact in (False, True):
        candidates = {entry: r for entry, (r, ok) in solutions.items() if ok or not exact}
        best = min(candidates.values(), default=None)
        winners = sorted(entry for entry, r in candidates.items() if r == best)
        for u, v in winners:
            assert check(START, STEP, u, v) == solutions[u, v][1]
        print("Saved", shape, "full required", exact, "count, first, ties, witness",
              len(candidates), best, len(winners), winners[:1])


def panel(all_patterns):
    # At R < D/2 all means congruent to A mod D lie inside the line.
    # Both sides occupy alternating rows, with the extreme rows forced.
    candidates = [(shape, x, y) for shape, patterns in all_patterns.items()
                  for x, y in patterns if full(x, y) and x[-1] == y[-1] == 6]
    answers = {shape: set() for shape in LIMITS}
    lines = list(census())
    assert len(lines) == len(set(lines)) == 596
    corners = 0
    n = 15_014//6
    for a, d in lines:
        # Two extreme rows with identical offset must avoid 2 and 3, so 6|h.
        negative, positive = [], []
        for i in range(7):
            row = prime_row(a+2*i*d, n)
            negative.append(int.from_bytes(row[:n], "big"))
            positive.append(int.from_bytes(row[n+1:], "little"))
        corners += (negative[0] & negative[6] & positive[0] & positive[6]).bit_count()
        for shape, x, y in candidates:
            for sign, left, right in ((-1, negative, positive), (1, positive, negative)):
                if shape == (4, 4) and sign == 1:
                    continue
                hits = left[0]
                for i in x[1:]:
                    hits &= left[i]
                for j in y:
                    hits &= right[j]
                while hits:
                    bit = hits & -hits
                    hits -= bit
                    h = 6*(1+(bit.bit_length()-1)//8)
                    u = tuple(a+2*d*i+sign*h for i in x)
                    v = tuple(a+2*d*j-sign*h for j in y)
                    assert check(a, d, u, v)
                    answers[shape].add((h, a, d, u, v))
    assert corners == 2635
    for shape, matches in answers.items():
        print("Panel", shape, "solutions, distinct windows, first", len(matches),
              len({(a, d) for _, a, d, _, _ in matches}), min(matches, default=None))


def main():
    patterns = {shape: layouts(*shape) for shape in LIMITS}
    for radius in sorted(set(LIMITS.values())):
        left, right = masks(radius)
        for shape, arrangements in patterns.items():
            if LIMITS[shape] != radius:
                continue
            exact = [(x, y) for x, y in arrangements if full(x, y)]
            assert all({i+j for i in x for j in y} == TARGET for x, y in exact)
            fixed = [sorted(set.intersection(*map(set, side))) for side in zip(*exact)]
            print("Layouts", shape, "unrestricted, full, forced, full spans", len(arrangements),
                  len(exact), fixed, sorted(Counter(x[-1] for x, _ in exact).items()))
            saved(shape, arrangements, left, right)
    panel(patterns)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
