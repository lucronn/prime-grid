"""Small exact controls for sign reversal and cyclic boundary queries."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, gcd


def multiply(x, y):
    value = 0
    while y:
        if y & 1:
            value ^= x
        y >>= 1
        x = (x << 1) ^ (0x13 if x & 8 else 0)
    return value


def conjugate(x):
    square = multiply(x, x)
    return multiply(square, square)


PRODUCT = [[multiply(x, y) for y in range(16)] for x in range(16)]
ALPHA = (1, 8, 12, 10, 15)
assert all(PRODUCT[8][x] == ALPHA[(i+1) % 5] for i, x in enumerate(ALPHA))


def word(bits):
    result = 0
    for j, bit in enumerate(bits):
        if bit:
            result ^= ALPHA[j % 5]
    return result


def cyclic(bits):
    denominator = 1 ^ ALPHA[len(bits) % 5]
    inverse = PRODUCT[denominator].index(1)
    return PRODUCT[word(bits)][inverse]


def all_symmetric():
    counts = Counter()
    for q in (11, 13):
        for b in range(q):
            w = q//gcd(b, q)
            for mask in range(1 << (q//2)):
                left = [(mask >> j) & 1 for j in range(q//2)]
                tape = left+[0]+left[::-1]
                prefixes = [cyclic([tape[(a+j*b) % q] for j in range(w)]) for a in range(q)]
                for a, value in enumerate(prefixes):
                    assert prefixes[(b-1-a) % q] == PRODUCT[ALPHA[-1]][conjugate(value)]
                    counts["prefixes"] += 1
                    total = 0
                    for size in range(1, 9):
                        if tape[(a+(size-1)*b) % q]:
                            total ^= ALPHA[(size-1) % 5]
                        end = prefixes[(a+size*b) % q]
                        assert total == value ^ PRODUCT[ALPHA[size % 5]][end]
                        if size >= 2 and (2*a+1+(size-1)*b) % q == 0:
                            assert total == value ^ PRODUCT[ALPHA[(size-1) % 5]][conjugate(value)]
                            counts["forced queries"] += 1
        for size in range(2, 9):
            rows = []
            for b in range(q):
                a = (-(1+(size-1)*b)*pow(2, -1, q)) % q
                row = [(a+j*b) % q for j in range(size)]
                assert row[::-1] == [q-1-j for j in row]
                rows.append(row)
            for j in range(size):
                image = {row[j] for row in rows}
                assert len(image) == (1 if 2*j == size-1 else q)
            assert len({(row[0], row[1]) for row in rows}) == q
            counts["forced laws"] += 1
    print("All symmetric masks", dict(counts))


def aliases():
    size, shift = 4, 5
    counts = Counter()
    for q in (23, 33, 69):
        for b in range(q):
            w = q//gcd(b, q)
            if w <= 3*size+5:
                continue
            for a in range(q):
                orbit = [(a+j*b) % q for j in range(w)]
                if any(min(2*r+1, 2*q-2*r-1) >= q-4 for r in (a, orbit[shift])):
                    continue
                mirror = q-1-a
                s = orbit.index(mirror) if mirror in orbit else None
                first = [int(j == a or j == mirror) for j in orbit]
                other = [int(j == orbit[shift] or j == q-1-orbit[shift]) for j in orbit]
                agrees = cyclic(first) == cyclic(other)
                split = word(first[:size]) == 1 and word(other[:size]) == 0
                if s is None or s > shift+size:
                    assert agrees and split
                    counts["aliases"] += 1
                    counts["separate orbits"] += s is None
                else:
                    counts["failed without guard"] += not (agrees and split)
    assert counts["separate orbits"] and counts["failed without guard"]
    print("Single-boundary masks", dict(counts))


def descend(bits):
    lo, hi = 0, len(bits)
    endpoints = {lo, hi}
    assert word(bits)
    while hi-lo > 1:
        mid = (lo+hi)//2
        endpoints.add(mid)
        if word(bits[lo:mid]):
            hi = mid
        else:
            lo = mid
    assert bits[lo]
    return lo, endpoints


def recovery():
    counts = Counter()
    for depth in range(1, 5):
        size = 2**depth
        for mask in range(1 << (size//2)):
            half = [(mask >> j) & 1 for j in range(size//2)]
            full = half+half[::-1]
            partial, total = word(half), word(full)
            assert total == partial ^ PRODUCT[ALPHA[(size-1) % 5]][conjugate(partial)]
            if not total:
                counts["lost nonzero half"] += bool(partial)
                continue
            index, ends = descend(full)
            other, short = descend(half)
            assert index == other
            assert {min(j, size-j) for j in ends} == short
            assert len(short) == depth+1
            counts["identical paths"] += 1
    assert counts["lost nonzero half"]
    for bits, cap in ((16, 361), (32, 92_681)):
        assert 1+cap+comb(cap, 2) <= 2**bits < 2+cap+comb(cap+1, 2)
    print("Recovery", dict(counts))


def pairwise_law():
    for n in range(2, 13):
        for p in (Q(1, 2*n), Q(1, n), Q(1, n-1)):
            mass = {pair: p*p for pair in combinations(range(n), 2)}
            for i in range(n):
                mass[(i,)] = p-(n-1)*p*p
            mass[()] = 1-sum(mass.values())
            assert min(mass.values()) >= 0
            for i in range(n):
                assert sum(v for subset, v in mass.items() if i in subset) == p
            assert 1-mass[()] == n*p-comb(n, 2)*p*p
    budget = 2**23
    p = Q(".87")/budget
    optimum = budget*p-comb(budget, 2)*p*p
    assert optimum < Q(".49155005")
    print("Pairwise floor at maximum", float(optimum))
    for width, leaves in ((2**16, 127), (2**16, 105), (2**19, 15), (2**19, 14), (2**22, 2)):
        cap = width*leaves//2
        assert cap*p <= Q(".435")
        print("Width, total leaves, reflected slots, expected hits", width, leaves, cap, float(cap*p))


if __name__ == "__main__":
    all_symmetric()
    aliases()
    recovery()
    pairwise_law()
