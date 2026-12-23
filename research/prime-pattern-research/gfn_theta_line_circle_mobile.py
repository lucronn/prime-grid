"""Mobile-degree controls on the common prime progression."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt

from gfn_aligned_supply import prime_count, prime_flags
from gfn_theta_line_circle_rectangle import box, direct


def affine_cases(candidates, points, counts):
    """Every translate of each slope is indexed by its numerator at zero."""
    step = candidates[1]-candidates[0]
    for numerator, denominator in ((1, 1), (-1, 1), (210, 1), (1, 2), (-2, 3)):
        c = step*denominator
        for j, d, u, v in points:
            intercept = d*denominator-numerator*j
            domain = [t for t in range(len(candidates))
                      if (numerator*t+intercept) % denominator == 0]
            assert domain == list(range(j % denominator, len(candidates), denominator))
            e = c*d-numerator*candidates[j]
            for t in domain:
                degree = (numerator*t+intercept)//denominator
                assert c*degree == numerator*candidates[t]+e
            delta = 8*numerator*c
            x = 2*numerator*candidates[j]+e
            rhs = e*e-4*numerator*c*v*v
            assert x*x-delta*u*u == rhs and rhs
            if delta < 0:
                counts["imaginary"] += 1
            elif isqrt(delta)**2 == delta:
                root = isqrt(delta)
                assert (x-root*u)*(x+root*u) == rhs
                counts["split"] += 1
            else:
                counts["real"] += 1
            counts["fractional"] += denominator != 1


def run_fits(u, d, initial, x, band, r):
    """Check u <= sqrt(d initial/2) + 2 r x / sqrt(band) by integer comparisons."""
    left = F(d*initial, 2)
    right = F(4*x*x, band)*r*r
    assert u*u >= left
    excess = u*u-left-right
    return excess <= 0 or excess*excess <= 4*left*right


def moving_cases(candidates, points, counts):
    length = len(candidates)
    x = isqrt(candidates[-1])+1
    assert candidates[-1] < 2*candidates[0]
    schedules = (
        [max(0, (3*j-5)//2) for j in range(length)],
        [-j//2 for j in range(length)],
        [isqrt(2*j+1) for j in range(length)],
        [3*(j >= length-1) for j in range(length)],
    )
    for shape in schedules:
        for j, d, u, _ in points:
            offset = d-shape[j]
            places = [t for t, y in enumerate(shape) if y+offset == d]
            assert len(places) == places[-1]-places[0]+1
            band = 1 << (d.bit_length()-1)
            r = 1+F(band*len(places), length)
            initial = candidates[places[0]]
            assert run_fits(u, d, initial, x, band, r)
            counts["needs_length"] += not run_fits(u, d, initial, x, band, 1)
            counts["run_boxes"] += 1
            counts["long_runs"] += len(places) >= length-1


def controls():
    for shift, start, orders in ((3, 673, (3, 5)), (5, 841, (9, 13))):
        counts = Counter()
        base = (5 << shift)
        assert start % 2 and base*start % 3 == 1
        primality = prime_flags(1+base*(start+8*42)*4)
        for rank in (1, 4):
            candidates = [1+base*(start+42*j)*rank for j in range(9)]
            assert min(candidates) % 8 == 1 and all(gcd(n, 30) == 1 for n in candidates)
            for order in orders:
                points = []
                for j, n in enumerate(candidates):
                    hits = direct(n, *box(n, order))
                    primitive = [(u, v) for u, v in hits if gcd(u, v) == 1]
                    assert primality[n] == all(n % p for p in range(3, isqrt(n)+1, 2))
                    assert not primality[n] or primitive
                    counts["boxes"] += 1
                    counts["prime_boxes"] += primality[n]
                    for u, v in primitive:
                        d, rem = divmod(2*u*u-v*v, n)
                        assert rem == 0 and 0 < d <= 2*order*order
                        assert v and v*v*d <= 2*n and gcd(u, d) == 1
                        points.append((j, d, u, v))
                counts["primitive"] += len(points)
                affine_cases(candidates, points, counts)
                moving_cases(candidates, points, counts)
        assert counts["imaginary"] and counts["real"] and counts["split"]
        assert counts["prime_boxes"] and counts["long_runs"]
        if shift == 5:
            assert counts["needs_length"]
        print("Shift", shift, dict(counts))
    # Zero intercept is possible. Zero ordinate invalidates the nonzero-norm proof.
    assert (29, 1) in direct(41, *box(41, 6))
    assert (2*41)**2-8*29**2 == -4
    assert (3, 0) in direct(9, *box(9, 1))
    assert (2*2*9)**2-8*2*9*3**2 == 0


def packing():
    counts = Counter()
    for d in (1, 2, 7, 14, 17, 23, 31, 34, 41, 46, 49, 71):
        for slope in range(d):
            if (slope*slope-2) % d:
                continue
            for a8, c in ((1, 65), (3, 64), (8, 16), (29, 8), (128, 16), (193, 48)):
                for g in (1, 2, 4, 8, 16, 32, 64):
                    a_limit = a8//(8*g)
                    c_limit = c//g
                    number = 0
                    for k in range(-c_limit, c_limit+1):
                        first = (-a_limit+slope*k+d-1)//d
                        last = (a_limit+slope*k)//d
                        for h in range(first, last+1):
                            if h == k == 0:
                                continue
                            z = d*h-slope*k
                            assert (z*z-2*k*k) % d == 0
                            assert 2*max(abs(z), abs(k))**2 >= d
                            number += 1
                    # Subtract the area term before squaring the perimeter inequality.
                    excess = d*g*g*number-a8*c
                    assert excess <= 0 or excess**2 <= 36*c*c*d*g*g
                    counts["pairs"] += number
                    counts["boxes"] += 1
                    counts["needs_edge"] += excess > 0
                    counts["empty"] += not number
    assert counts["needs_edge"] and counts["empty"]
    print("Dual spacing", dict(counts))


def class_step(modulus):
    step = 1
    count = 0
    remaining = modulus
    for p in range(2, modulus+1):
        if remaining % p:
            continue
        count += 1
        k = 0
        while remaining % p == 0:
            k += 1
            remaining //= p
        step *= p**((k+1)//2)
    assert step*step >= modulus and modulus % step == 0
    return step, count


def parabolas():
    for moduli in (range(1, 101), (105, 121, 125, 128, 144, 169, 243, 256, 289, 343, 361, 441, 512)):
        counts = Counter()
        for m in moduli:
            step, factors = class_step(m)
            for a, b, c in ((1, 0, 0), (1, 0, -1), (1, 1, 0), (1, -5, 6),
                            (-2, 1, 1), (2, 3, 0), (-3, -1, 4), (6, 35, -41),
                            (3, 4, 7), (5, 2, 1), (8, -9, 1), (5, 0, -9)):
                assert gcd(a, b, c, m) == 1
                roots = [d for d in range(m) if (a*d*d+b*d+c) % m == 0]
                assert len({d % step for d in roots}) <= 2**(factors+1)
                counts["moduli"] += 1
                counts["compressed"] += len(roots) > 2**(factors+1)
                counts["empty"] += not roots
                if not roots:
                    continue
                limit = 4*m+2
                pairs = [(d, (a*d*d+b*d+c)//m) for d in range(1, limit+1)
                         if (a*d*d+b*d+c) % m == 0]
                levels = [j for _, j in pairs]
                span = max(levels)-min(levels)+1
                assert len(pairs) <= 2**(factors+3)*(isqrt(span)+1)
                counts["two_branches"] += len(set(levels)) < len(levels)
                triple = min(zip(pairs, pairs[1:], pairs[2:]), key=lambda t: t[2][0]-t[0][0])
                (x, j), (y, k), (z, l) = triple
                assert (z-x)*len(pairs) <= 6*limit
                determinant = (y-x)*(z-x)*(z-y)
                assert determinant % m == 0
                leading = F((l-j)*(y-x)-(k-j)*(z-x), determinant)
                middle = F(k-j, y-x)-leading*(x+y)
                constant = j-leading*x*x-middle*x
                assert (leading*m, middle*m, constant*m) == (a, b, c)
                counts["triples"] += 1
        assert counts["compressed"] and counts["two_branches"]
        print("Inverse quadratics", dict(counts))
    step, factors = class_step(105)
    assert len({d % step for d in range(105) if 105*d*d % 105 == 0}) > 2**(factors+1)


def margins():
    x = 166_096_418
    s = 112_000_000
    p_min, p_max = 48_402_916, 48_402_919
    assert 332_192_808-26-s-p_max-4 >= 171_789_859
    starts = 171_789_858-7_355_254-6*26
    leaf = 65_536+23
    assert starts == 164_434_448
    assert 2*x+2 < 2**29
    assert prime_count(1 << 22) == 295_947
    assert 34**22 < 2*33**22
    cutoff = 132_000_000
    large = x-cutoff//2+1+34+5*295_947+F(4*x+6, 22)
    assert large < cutoff
    affine = cutoff+29+32_000_000+leaf-starts
    assert affine < -100_000
    print("Affine high bands, all-function probability exponent", large, affine)
    threshold = 109_200_000
    assert 2_063_689*25+3*(2*x+4-threshold)-p_min < 25*27_000_000
    inverse = max(threshold-starts, 27_000_000+3-starts//2)+55_000_000+leaf
    assert inverse < -100_000
    print("Inverse quadratic probability exponent", inverse)
    low = 80_000_000
    z = 2*x-54_500_000
    low_cost = (
        z-s-p_min+(low+28*4)//2,
        F(z, 3)+F(5*low+28*64, 6),
        s//2+13_416_000+low,
        F(x, 2)+F(p_max, 4)+F(3*low+28*16, 4),
        x+F(2_063_687-s, 2)+(low+28*4)//2,
    )
    assert max(low_cost)+160+3 < 159_231_408
    assert 159_231_408+leaf-starts < -5_000_000
    assert 2_063_689*25+160_000_001-p_min < 25*6_550_000
    assert 1+160_000_001 < 2**28
    assert (1+7*28)+2 < 3*69
    assert x-low < s
    for high, trials in ((109_200_001, 17_000_000), (160_000_000, 200_000)):
        costs = (
            F(2*x+high, 3),
            2*x-low-s+6_550_000,
            x-s//2+6_550_000,
        )
        upper = max(costs)+120+28+trials+leaf-starts
        assert upper < -100_000
        print("Mobile bands and probability exponent", high, costs, upper)


if __name__ == "__main__":
    controls()
    packing()
    parabolas()
    margins()
