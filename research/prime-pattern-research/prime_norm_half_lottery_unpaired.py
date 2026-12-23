"""Explicit bounds for rational affine pairing in the real quarter square."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt
from time import process_time_ns

import numpy as np

from prime_norm_half_lottery_corners import prescribed, shared_calibration
from prime_norm_half_lottery_lifts import simple


def conic(v, t):
    return 18*v*v-3*v+24*t*t+9*t+1


def graph(q):
    low = [0]*q
    for v in range(q):
        low[(18*v*v-3*v) % q] = v
    return [low[(-24*t*t-9*t-1) % q] for t in range(q)]


def corner(j, values):
    q = 1 << j
    points = []
    for t, v in enumerate(values):
        assert conic(v, t) % q == 0
        if t < q//4:
            assert v == simple(6, -1, 8*t*t+3*t+pow(3, -1, q), (t+1) % 2, q)
            if v >= 3*q//4:
                points.append((v-q, t))
    if j >= 6:
        assert len(points) % 2 == shared_calibration(j-1, prescribed(j-1), Counter())[0]
    return points


def eliminant(move, t):
    """After subtracting the v² term, substitute the residual linear equation."""
    a, b, c, e, f, g, d = move
    x, y = b*t+c, f*t+g
    lead = 18*a*a+24*e*e
    linear = 18*(36*a*x+48*e*y-3*d*a+9*d*e)+3*lead
    constant = 18*(18*x*x+24*y*y-3*d*x+9*d*y+d*d)-lead*conic(0, t)
    return 18*constant**2+3*linear*constant+conic(0, t)*linear**2


def coefficients(move):
    """Recover the ordinary polynomial by exact Newton interpolation."""
    row = [eliminant(move, t) for t in range(5)]
    basis = [1]
    result = [0]*5
    for order in range(5):
        scale, rem = divmod(row[0], factorial(order))
        assert rem == 0
        for i, x in enumerate(basis):
            result[i] += scale*x
        basis = [x-order*y for x, y in zip([0]+basis, basis+[0])]
        row = [y-x for x, y in zip(row, row[1:])]
    return result


def integer_tests():
    q = 256
    values = graph(q)
    stats = Counter()
    coefficients_grid = [range(-1, 2)]*6
    for move in product(*coefficients_grid, (1, 2)):
        a, b, c, e, f, g, d = move
        poly = coefficients(move)
        assert sum(map(abs, poly)) < 2**32*d**4
        if not any(poly):
            assert move == (1, 0, 0, 0, 1, 0, 1)
            stats["identities"] += 1
            continue
        stats["moves"] += 1
        degree = max(i for i, x in enumerate(poly) if x)
        leading = poly[degree]
        valuation = (leading & -leading).bit_length()-1
        roots = hits = 0
        for t, v in enumerate(values):
            x, y = a*v+b*t+c, e*v+f*t+g
            valid = (18*x*x+24*y*y-3*d*x+9*d*y+d*d) % q == 0
            out = 0
            for coef in reversed(poly):
                out = out*t+coef
            if valid:
                assert out % q == 0
                hits += 1
            roots += int(out % q == 0)
        if valuation < 8:
            if degree:
                bits = (8-valuation+degree-1)//degree
                assert roots <= degree*(q >> bits)
                stats["nontrivial bounds"] += int(degree < 1 << bits)
            else:
                assert roots == 0
        stats["lifted congruences"] += hits
    print("elimination", dict(stats))


def isometries(limit):
    """Primitive norm-one multipliers with both choices of conjugation."""
    for d in range(1, limit+1):
        for b in range(-d, d+1):
            square = d*d-3*b*b
            if square < 0:
                continue
            a = isqrt(square)
            if a*a != square or gcd(a, b, d) != 1:
                continue
            for signed, sign in product((a, -a), (1, -1)):
                if (signed, b, sign) != (1, 0, 1):
                    yield signed, b, d, sign


def rotation_tests(points, q, moves, stats, denominators):
    destinations = set(points)
    covered = set()
    modular = 0
    inverse = pow(49, -1, q)
    for v, t in points:
        x, y = 24*v-2, 16*t+3
        norm = x*x+3*y*y
        assert norm == 32*conic(v, t)-1
        for a, b, d, sign in moves:
            horizontal = a*x-3*sign*b*y
            vertical = b*x+sign*a*y
            if (horizontal+2*d) % (24*d) or (vertical-3*d) % (16*d):
                continue
            assert d > 1 and d % 2 and d % 3 and norm % d == 0
            target = ((horizontal+2*d)//(24*d), (vertical-3*d)//(16*d))
            assert conic(*target) == conic(v, t)
            stats["integral"] += 1
            if target in destinations and target != (v, t):
                covered.add((v, t))
                denominators.add(d)
                stats["internal"] += 1

        # The signed rotation is a permutation modulo q even at nonintegral images.
        first = -47*v-16*t+5
        second = 12*v-47*t-19
        moved = (first*inverse % q-q, second*inverse % q)
        assert conic(*moved) % q == 0
        if moved in destinations and (first % 49 or second % 49):
            modular += 1
    stats["modular only"] += modular
    stats["point maps"] += len(points)*len(moves)
    return len(covered), modular


def unrestricted_pairs(points, stats):
    """Pair points at fixed ordinary norm and check each rational rotation."""
    remaining = {}
    for v, t in points:
        level = conic(v, t)
        u, w = 24*v-2, 16*t+3
        if level not in remaining:
            remaining[level] = u, w
            continue
        x, y = remaining.pop(level)
        d = x*x+3*y*y
        a = u*x+3*w*y
        b = w*x-u*y
        assert a*a+3*b*b == d*d
        assert (a*x-3*b*y, b*x+a*y) == (d*u, d*w)
        stats["unrestricted pairs"] += 1
    return len(remaining)


def diagonal_counts(q):
    """Count zero, one or two hits per admissible diagonal from its even root."""
    side = q//4
    period = 2*side
    inverse = pow(7, -1, period)
    counts = Counter()
    for r in range(1, side//2+1):
        s = 4*r-1
        z = simple(42, 21-96*r, 96*r*r-39*r+4, r % 2, side)
        even = 2*z
        odd = ((8*s+1)*inverse-even) % period
        lo, hi = max(1, s-side+1), min(side, s)
        counts[s] = int(lo <= even <= hi)+int(lo <= odd <= hi)
    return counts


def reflection_tests(points, q, stats):
    side = q//4
    direct = Counter(t-v for v, t in points)
    counts = diagonal_counts(q)
    assert counts == direct
    assert max(counts.values()) <= 2
    stats["diagonals"] += len(counts)
    grid = set(points)
    hits = [0, 0, 0]
    for v, t in points:
        s = t-v
        numerator = 8*s+1
        for i, period in enumerate((0, q, 2*side)):
            if period:
                x = (numerator*pow(7, -1, period)+v) % period
            else:
                if numerator % 7:
                    continue
                x = numerator//7+v
            inside = 1 <= x <= side and 0 <= s-x < side
            if inside:
                assert (-x, s-x) in grid and x != -v
                hits[i] += 1
            if period == 2*side:
                assert inside == (direct[s] == 2)
    assert hits[0] <= hits[1] <= hits[2] == 2*sum(n == 2 for n in counts.values())
    return hits


def overlap_fractions():
    fractions = []
    for offsets in ((0,), range(-8, 9, 4), range(-8, 9, 2)):
        area = Fraction(0)
        for offset in offsets:
            peak = max(0, 7-abs(1+offset))
            area += Fraction(peak**2, 336)
        fractions.append(area)
    assert fractions == [Fraction(3, 28), Fraction(1, 6), Fraction(1, 3)]
    print("limiting overlap fractions", fractions)


def line_tests(j, points):
    q = 1 << j
    v = np.array([x for x, _ in points], dtype=np.int64)
    t = np.array([y for _, y in points], dtype=np.int64)
    tests = 0
    largest = 0
    for d in range(1, 32, 2):
        pairs = np.bincount((v % d)*d+t % d, minlength=d*d)
        main = q//16
        pair_error = abs(pairs*d*d-main)
        assert int(max(pair_error)) <= d*d*2**14*(j+1)**2*isqrt(q)
        tests += d*d
        for slope in range(d):
            counts = np.bincount((v-slope*t) % d, minlength=d)
            error = int(max(abs(counts*d-main)))
            assert error <= d*2**14*(j+1)**2*isqrt(q)
            largest = max(largest, error/d)
            tests += d
    return tests, largest


def fourier_tests(j, values):
    """Small independent floating-point control for the complete sums only."""
    q = 1 << j
    indices = np.arange(q, dtype=np.int64)
    phases = np.exp(2j*np.pi*indices/q)
    roots = np.array(values, dtype=np.int64)
    even = indices % 2 == 0
    maximum = 0
    for a in range(1, q, 2):
        spectrum = abs(np.fft.fft(phases[(a*roots) % q]))
        assert max(spectrum[even]) < 1e-8
        maximum = max(maximum, float(max(spectrum)))
    assert maximum <= 8*q**0.5+1e-8
    return maximum/q**0.5


def physical_bounds():
    # log(1+8 log B) < 14, using e > 27/10 and log 2 < 7/10.
    # The upper bound e < 11/4 also proves the lower product and tail margins.
    assert 11**40 < 4**40*2**60
    assert 4*8**8 > 11*7**8
    assert 32**192*2**192 < factorial(192)
    for j in (110_730_998, 166_096_016):
        k = j//1024
        assert (10+8*k*7)*10**13 < 27**14
        assert j+1 < 1 << 28
        lost = (j-4*k-32+3)//4
        outside = lost-7*k-13
        sieve = j//2-382*k-191-70
        lines = j//2-k+79-70
        assert min(outside, sieve, lines) > 90
        assert 2*(j//8)+70-j//2 < -(j//8)-12
        print("physical j,k", j, k, "error margins in bits", outside, sieve, lines)


if __name__ == "__main__":
    start = process_time_ns()
    integer_tests()
    overlap_fractions()
    maps = list(isometries(127))
    print("rational maps", len(maps), "first odd denominator", min(d for _, _, d, _ in maps if d > 1 and d % 2))
    stats = Counter()
    denominators = set()
    for j in range(4, 17, 2):
        q = 1 << j
        values = graph(q)
        points = corner(j, values)
        covered, modular = rotation_tests(points, q, maps, stats, denominators)
        remaining = unrestricted_pairs(points, stats)
        print("reflection hits", j, reflection_tests(points, q, stats))
        count, worst = line_tests(j, points)
        stats["residue tests"] += count
        if j <= 10:
            print("primitive Fourier ratio", j, fourier_tests(j, values))
        print("bits, points, covered, unmatched (unlimited), modular only, max line error",
              j, len(points), covered, remaining, modular, round(worst, 3))
    print("integer internal denominators", sorted(denominators))
    print("controls", dict(stats))
    physical_bounds()
    print("calculation CPU ms", (process_time_ns()-start)/1e6)
