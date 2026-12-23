"""CRT minors in integer counts and binary sections on the signed search window."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

from smooth import row_rank
from structure import primes_through
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import B, M


def costs():
    primes = primes_through(B)
    counts = Counter(p % 24 for p in primes if p % 8 in (1, 7))
    all_split = sum(counts.values())
    killed = counts[17]+counts[23]
    assert 80*all_split < 4_000_000-128 < M-4_000_000-128
    print("Frozen split classes", dict(counts))
    for depth, budget in ((19, all_split), (20, killed)):
        length = (2*94906265+(1 << depth)) >> depth
        active = length-length//3
        bits = budget//active
        print("Depth, length, selected upper, cube dimension", depth, length, active, bits)
        assert bits >= (169 if depth == 19 else 168)
    assert 4*(1 << 19)*280 < 1 << 30
    assert 4*(1 << 27) < 1 << 30


def unpaired():
    # At most one other selected position shares the low 27 bits of an index.
    n = 126_541_687
    gamma = F(6232, 10000)*F(6931, 10000)/2
    slack = F(1, 1 << 256)
    ordered = n*(1+slack)*2*(F(1154, 1000)*50/(gamma*(74_000_000-40)))**2+slack
    alone = F(1927089620, 10**9)-F(64030093622, 10**11)-ordered-n*slack
    assert ordered < F(33, 10000)
    assert alone > F(128, 100) and alone/n > F(1, 1 << 27)
    print("Ordered antipodal prime upper and conditional unpaired lower",
          float(ordered), float(alone))
    # A pair's frozen fraction is at most the one-slot product.
    crowded = ordered*241/50*F(B, B-1)**2+slack
    single = F(1927089620, 10**9)-F(64030093622, 10**11)-crowded-n*slack
    assert crowded < F(16, 1000) and single > F(127, 100)
    assert single/((1 << 19)*28) > F(1, 1 << 24)
    assert (F(1927089620, 10**9)/n-slack)*(1 << 26) > 1
    print("Ordered same-child upper and conditional singleton lower",
          float(crowded), float(single))


def roots(p, exponent):
    answers = [x for x in range(p) if (x*x-2) % p == 0]
    m = p
    for _ in range(1, exponent):
        answers = [x+m*((-((x*x-2)//m)*pow(2*x, -1, p)) % p) for x in answers]
        m *= p
    return answers


def residue_checks():
    stats = Counter()
    for p, e in ((7, 3), (17, 1), (23, 1), (31, 3), (41, 1)):
        modulus = p**(e+1)
        original = roots(p, e+1)
        assert len(original) == 2
        for y, x in product(range(1, p), range(p)):
            base = next(z*y % modulus for z in original if (z*y-x) % p)
            shifted = (base+p**e) % modulus
            assert (shifted-x) % p
            n = 2*y*y-shifted*shifted
            assert n % (p**e) == 0 and n % modulus
            stats["target"] += 1
            stats["no last lift"] += (2*y*y-base*base) % modulus == 0
    print("Nonzero shifts and last-lift controls", dict(stats))


def triangular():
    # Small signed minor with the two off-diagonal directions erased at 17 and 23.
    y = 7048
    n = 2*y*y-1
    assert all(n % p for p in range(2, isqrt(n)+1))
    counts, _, _ = coefficients(factor(y//2-1), y)
    shifts = [0, 23**2, 17**2, 23**2+17**2]
    rows = []
    for a, u in enumerate(shifts):
        row = 0
        for b, v in enumerate(shifts):
            x = 1+12*(u-v)
            assert x*x < 2*y*y
            value = counts[(x-1)//4]
            if a == b:
                assert value == 1
            if a & ~b:
                p = 17 if (a & ~b) & 1 else 23
                assert (2*y*y-x*x) % p == 0 and (2*y*y-x*x) % p**2
                assert value == 0
            row |= (value % 2) << b
        rows.append(row)
    assert row_rank(rows) == 4
    print("Actual integer minor, prime diagonal and binary rows", n, rows)


def grids():
    stats = Counter()
    data = factor(255)
    for y in range(8, 513, 8):
        if y % 3 == 0:
            continue
        answer, _, _ = coefficients(data, y)
        for stride in (4, 8, 16):
            for low in range(stride):
                full = [(u-low)//stride for u, value in answer.items()
                        if value % 2 and u % stride == low]
                assert all(-128 <= i < 128 for i in full)
                for j in (-23, -9, 0, 3, 11, 25):
                    def high(shift):
                        return sum(((i-shift) >> 7) & 1 for i in full) % 2
                    actual = high(j) ^ high(j+1)
                    assert actual == sum((i-j) % 128 == 0 for i in full) % 2
                    stats["translated differences"] += 1
                    stats["odd differences"] += actual
    for lo in range(64):
        word = 27+90*lo
        carry = word >> 7
        for hi in range(128):
            assert (27+90*(lo+64*hi)) >> 7 == 45*hi+carry
            stats["carries"] += 1
            stats["dropped carry"] += carry != 0
    print("Sign-bit translates and carry controls", dict(stats))


def cube_averages():
    tested = 0
    for primes in ((3, 5), (3, 5, 7)):
        modulus = prod(primes)
        steps = [modulus//p for p in primes]
        cube = [sum(a*d for a, d in zip(bits, steps))
                for bits in product((0, 1), repeat=len(steps))]
        for cut in (5, 7, 8):
            for a in range(1 << cut):
                subset = {r for r in range(modulus) if (r*r+3*r+a) % 11 < 4}
                hits = sum((u+x) % modulus in subset for u in range(modulus) for x in cube)
                assert hits == len(cube)*len(subset)
                tested += 1
    print("Cube translation means", tested)


if __name__ == "__main__":
    costs()
    unpaired()
    residue_checks()
    triangular()
    grids()
    cube_averages()
