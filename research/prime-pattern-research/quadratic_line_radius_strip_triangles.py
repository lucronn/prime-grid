"""Triangular collapse, projected masks, and weighted overlap controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, isqrt

from quadratic_line_radius_strip_octant import population
from quadratic_line_radius_strip_ternary_line import positive


def unary(index):
    if index < 0 or index % 16:
        return 0
    square = 24*(index//16)+1
    return int(isqrt(square)**2 == square)


def triangular(u):
    return (u*u-1)//8


def identity(limit):
    mask = (1 << limit)-1
    bits = 1
    for shift in range(1, limit):
        for multiple in (shift, 4*shift, 8*shift):
            if multiple < limit:
                bits ^= (bits << multiple) & mask
    result = 0
    for u in range(1, isqrt(8*limit-7)+1, 2):
        result ^= bits << triangular(u)
    assert all((result >> j) & 1 == unary(j) for j in range(limit))
    print("Euler coefficients, ones, collapsed ones", limit, bits.bit_count(),
          (result & mask).bit_count())


def projected(a, P, stats):
    _, W, labels = population(a, P)
    positions = [(v-13)//24 for v in labels]
    markers = sum((positive(v, 4) % 2) << i for i, v in enumerate(labels))
    X = 3**(3*a-1)
    by_residue = {}
    for u in range(1, isqrt(X//3+1)+1, 2):
        by_residue.setdefault(3*u*u % (8*W*W), []).append(u)
    observed = {}
    for index, pos in enumerate(positions):
        for u in range(1, 40, 2):
            r = pos+triangular(u)
            if 24*r > X:
                continue
            row = 0
            for v in by_residue[(24*r+16-labels[0]) % (8*W*W)]:
                value = 24*r+16-3*v*v
                if value in labels:
                    row ^= 1 << labels.index(value)
            direct = 0
            for i, s in enumerate(positions):
                odd_square = 8*(r-s)+1
                if odd_square > 0 and isqrt(odd_square)**2 == odd_square:
                    direct |= 1 << i
            assert row == direct and (row >> index) & 1
            observed[r] = row
            stats["singular incidences"] += gcd(u, W) > 1
            stats["incidences"] += 1
    for r, row in observed.items():
        stats["changed by clipping"] += unary(r) != (row & markers).bit_count() % 2
        stats["same projected row"] += row.bit_count() == 1
    stats["queries"] += len(observed)
    rows = list(observed.values())[:12]
    xor = [0]
    for row in rows:
        xor += [old ^ row for old in xor]
    assert all(((mask & markers).bit_count() % 2) == sum(
        (row & markers).bit_count() for i, row in enumerate(rows) if word >> i & 1) % 2
        for word, mask in enumerate(xor))
    stats["XOR masks"] += len(xor)
    stats["cancelling nonempty"] += xor.count(0)-1


def distance_controls(stats):
    for W in (9, 15, 21, 45):
        for g in range(1, W+1):
            if W % g:
                continue
            m = W//g
            # Odd triangular parameters with the same squared residue and
            # common shift difference. Choose two reduced parts in one bin.
            for A in range(8*m+1, 32*m, 2):
                B = A+2*m
                if gcd(A, m) == 1 and (g*A).bit_length() == (g*B).bit_length():
                    break
            else:
                raise AssertionError("no example")
            d1, d2 = 2*g*A, 2*g*B
            e1, e2 = 2*g*(m+1)*B, 2*g*(m+1)*A
            assert d1*e1 == d2*e2
            u, other = (d1+e1)//2, (d2+e2)//2
            v, partner = (e1-d1)//2, (e2-d2)//2
            assert min(u, other, v, partner) > 0
            assert all(x % 2 for x in (u, other, v, partner))
            assert gcd(u, W) == g and (u-other) % (2*W*W//g) == 0
            assert (v-partner) % W == 0
            assert triangular(u)-triangular(v) == triangular(other)-triangular(partner)
            first, second = d1//gcd(d1, d2), d2//gcd(d1, d2)
            assert (second-first) % m == 0 and first*second > 2*m*m
            stats["examples"] += 1
            stats["loss needed"] += second-first < W
        for e in (1, 2, 3):
            modulus = W**e
            periods = [p**((valuation(modulus, p)+1)//2)
                       for p in (3, 5, 7) if modulus % p == 0]
            first = {}
            for v in range(1, 2*modulus+1, 2):
                residue = v*v % modulus
                first.setdefault(residue, v)
                w = first[residue]
                for power in periods:
                    assert not ((v-w) % power and (v+w) % power)
                stats["root comparisons"] += 1


def valuation(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def weighted():
    tests = 0
    for size in range(1, 9):
        weights = [1+(5*j+2) % 7 for j in range(size)]
        words = list(product((0, 1), repeat=size))
        for i in range(size):
            suffix = sum(weights[i:])
            for delta in range(suffix//2+1, suffix+1):
                # Keep any greedy packing at the required distance.
                pool = []
                for word in words:
                    if all(sum(w for w, a, b in zip(weights[i:], word[i:], old[i:])
                               if a != b) >= delta for old in pool):
                        pool.append(word)
                assert len(pool)*(2*delta-suffix) <= 2*delta
                tests += 1
    print("Weighted suffix tests", tests)


def production():
    base = 332_192_812
    W_low, W_high = 78_965_863, 80_043_733
    sign_bits = 1_077_870
    assert base < 2**29 and 4*W_high+2 < 2**29
    large = (base-4*W_low+13)//14+1
    assert large <= 1_166_384
    cost = 29*2**14+large+sign_bits+58
    assert cost < 2_720_000
    # Radius spread X/2^128 over the derivative of 3u², step 2W²/g.
    supply = 166_096_405-128-3-1-2*W_high-1
    assert supply > 6_000_000
    assert 2_720_000+3_000_000+1 < supply
    print("Large occurrence bits, overlap exponent, supply exponent", large, cost, supply)


def extra_sieve():
    for hits in range(141):
        lower = sum((-1)**i*comb(hits, i) for i in range(70))
        assert lower <= (hits == 0) <= lower+comb(hits, 70)
    log2_low, log2_high = F(".69314"), F(".69315")
    y, z = 24*log2_low, 80_000*log2_high
    ratio = z*(1+1/(2*z*z))/(y*(1-1/(2*y*y)))
    assert ratio < 4000
    assert sum(F(17, 2)**i/factorial(i) for i in range(24)) > 4000
    assert 2*4000**2 < 2**25
    assert 17**70 * 2**46 < factorial(70)
    assert 69*(80_000+1)+7 < 6_008_806-120
    assert 2_720_000+3_000_000+1 < 6_008_806-26
    print("Bonferroni checks, inverse product ratio cap", 141, float(ratio))


if __name__ == "__main__":
    identity(8192)
    censuses = Counter()
    for height, wheel in ((5, 7), (7, 35)):
        projected(height, wheel, censuses)
    assert censuses["changed by clipping"] and censuses["cancelling nonempty"]
    print("Actual masks", dict(censuses))
    examples = Counter()
    distance_controls(examples)
    assert examples["loss needed"]
    print("Residue controls", dict(examples))
    weighted()
    production()
    extra_sieve()
