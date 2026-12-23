"""Shared wheel sections, cyclic ambiguity and adaptive residue costs."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm

import numpy as np
from flint import arb, ctx

from quadratic_line_cartier import ideal_points
from quadratic_line_proth_fold import B, K_BITS, W, X_BITS
from quadratic_line_radius import H, dyadic_high_words, scalar_price
from quadratic_line_radius_code import CircleField
from theta_decode import Field


P = 65_537
PERIODS = (1, 3, 7, 17, 31, 127, 257, P)


def xor_sum(values):
    result = 0
    for term in values:
        result ^= term
    return result


def folded(sequence, period):
    result = np.zeros(period, dtype=np.uint8)
    np.bitwise_xor.at(result, np.arange(len(sequence)) % period, sequence)
    return result


def section_checks():
    field = CircleField()
    small = Field(3)
    root = small.generator()
    weights = [field.power(field.alpha, t*t) for t in range(1, 725, 2)]
    stats = Counter()
    misses = Counter()
    for k in range(4, 10):
        width = 2*4**k
        a = width-1
        table = dyadic_high_words(k, stats)
        for wheel in (1, 7):
            top = (a*a-1)//(width*wheel**2)
            section = (table[:top*wheel**2+1:wheel**2] % 2).astype(np.uint8)
            assert len(section) == top+1 and section[0] == 0
            cyclic = {p: folded(section, p) for p in PERIODS}
            stats["fold accesses"] += len(section)*len(PERIODS)
            for u in range(1, 12, 2):
                if u*u > top:
                    continue
                slopes = range(1, isqrt(top)//u+1, 2)
                quotient = section[::u*u]
                assert len(quotient) == 1+top//(u*u)
                hits = []
                for i, t in enumerate(slopes):
                    label = a*a-width*(wheel*u*t)**2
                    flag = sum(y % 2 for _, y in ideal_points(label)) % 2
                    assert flag == quotient[t*t] == section[(u*t)**2]
                    if flag:
                        hits.append(i)
                    stats["labels"] += 1
                truth = xor_sum(weights[i] for i in hits)
                gamma = field.power(field.alpha, pow(u*u, -1, P))
                moved = xor_sum(field.power(gamma, (u*t)**2) for t in slopes if section[(u*t)**2])
                assert truth == moved
                # The smaller field exposes a singular multiplier even at miniature height.
                v = u
                stride = 1
                while v % 7 == 0:
                    v //= 7
                    stride *= 49
                lifted = section[::stride]
                transfer = small.power(root, pow(v*v, -1, 7))
                miniature = xor_sum(small.power(root, t*t) for t in slopes if quotient[t*t])
                assert miniature == xor_sum(small.power(transfer, (v*t)**2)
                                              for t in slopes if lifted[(v*t)**2])
                if wheel*u % 7 == 0:
                    assert all(small.power(point, (wheel*u)**2) != root for point in range(1, 8))
                    stats["blocked moves"] += 1
                    stats["extra section"] += u % 7 == 0
                for p, values in cyclic.items():
                    word = xor_sum(weights[i] for i, t in enumerate(slopes)
                                   if values[(u*t)**2 % p])
                    misses[p] += word != truth
                    if p > top:
                        assert word == truth
                    stats["fold lookups"] += len(slopes)
                stats["quotient cells"] += len(quotient)-1
                stats["batches"] += 1
                stats["nonzero"] += bool(truth)
    assert stats["blocked moves"] and stats["extra section"] and misses[1] and misses[127]
    print("Shared sections", dict(stats))
    print("Wrong cyclic outputs", dict(misses))


def overlap_checks():
    stats = Counter()
    for k, r, wheel in product((18, 24, 30), range(1, 5), (1, 7)):
        bits = k-wheel.bit_length()-2*r-10
        if bits < 0:
            continue
        n = 2**r
        width = 2*4**k
        top = ((width-1)**2-1)//(width*wheel**2)
        floor = isqrt(width//(2*n*wheel)**2)
        start = floor+1+floor % 2
        length = 2**bits
        samples = range(length) if length <= 32 else (*range(16), *range(length-16, length))
        seen = set()
        for i in samples:
            u = start+2*i
            end = top//(u*u)
            assert (2*n-1)**2 <= end < 4*n*n
            for j in range(1, end+1):
                assert j*u*u not in seen
                seen.add(j*u*u)
                stats["cells"] += 1
            stats["starts"] += 1
        stats["intervals"] += 1
    print("Disjoint complete quotients", dict(stats))


def transcript(i, j):
    a = i % 6
    b = j % (4 if a % 2 else 9)
    c = i % (10 if b % 3 else 15)
    d = j % (6 if c % 2 else 5)
    return a, b, c, d


def adaptive_controls():
    stats = Counter()
    size = 96
    buckets = defaultdict(set)
    for x, y in product(range(size), repeat=2):
        buckets[transcript(x, y)].add((x, y))
    for answers, pairs in buckets.items():
        a, b, c, _ = answers
        first = lcm(6, 10 if b % 3 else 15)
        second = lcm(4 if a % 2 else 9, 6 if c % 2 else 5)
        x, y = next(iter(pairs))
        expected = set(product(range(x % first, size, first), range(y % second, size, second)))
        assert pairs == expected
        stats["rectangles"] += 1
        stats["points"] += len(pairs)
        stats["hidden bit violations"] += len({int(i >= size//2) for i, j in pairs}) > 1
    assert stats["hidden bit violations"]
    print("Adaptive period controls", dict(stats))


def budget():
    index = K_BITS-H-2*13-10
    assert pow(2, 16, P) == P-1 and pow(2, 32, P*P) != 1
    assert P % 8 == 1 and P <= 2**20
    print("Extension degree over decoder field, bytes per dense element", P**2, 4*P**2)
    lower = X_BITS-2*H-1
    assert 8*320*10**9*365*86400 < 2**67
    print("Full table bits and pass years, binary lower exponents", lower, lower-67)
    # A reduced ratio a/b>1 between colliding multipliers has b<2n.
    assert Q(1, 2**21) < Q(1, 2*8192)
    assert index-9_000_000-1 > 73_000_000
    # Any progression step P0 below the bit budget removes at most log2(P0)/25 primes.
    penalty = Q(2*9_000_000, 25*(B-1))
    selector = Q(".000001239318653")/(1-penalty)
    assert selector < Q(".000001267")
    assert 72_000_000+2*25+256 < 73_000_000
    print("Fixed-output cap, ten slots", float(selector), 10*float(selector))
    exceptional = arb(W)*(1/arb(P)+arb(2)**-256)*arb(".00000124")
    loss = scalar_price(8192, 1024)-exceptional
    assert loss > arb(".5052")
    print("Skip singular multiplier loss and residual floor", exceptional.str(12), loss.str(12))
    # p^2 valuations are already rare enough to discard entire batches.
    rare = arb(1024)*(1/arb(P)**2+arb(2)**-256)
    assert rare < arb(".000000239")
    print("Probability of any twice-divisible multiplier", rare.str(12))


if __name__ == "__main__":
    ctx.threads = 1
    section_checks()
    overlap_checks()
    adaptive_controls()
    with ctx.workprec(128):
        budget()
