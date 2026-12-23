"""Check simultaneous lifts, short reduction digits and the cost of a common exponent."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, gcd, lcm, prod
from time import process_time

from flint import fmpz_poly

from cycle_bit import SQUARE_SECONDS
from quadratic_line_power import (Line, ONE, add, adjugate, centered, height, multiply, norm,
                                  scalar_map, scale, slope, square, sub)
from quadratic_line_start import K_BITS
from structure import primes_through


def scalar(vector, basis, n):
    return sum(x*y for x, y in zip(vector, basis)) % n


def evaluate(x, denominator, mapping, n):
    divisor = scalar(denominator, mapping, n)
    if gcd(n, divisor) != 1:
        return None
    return scalar(x, mapping, n)*pow(divisor, -1, n) % n


def shared_lifts(lines, counts):
    line = lines[0]
    z = Line(line.k, line.j, 0, line.sign)
    top = scale(z.gamma, -1)
    bottom = scale(slope(ONE, line.sign), 1 << line.shift)
    assert abs(norm(bottom)) == 2 << (4*line.shift)
    cls = []
    for row in lines:
        n = row.candidate()[0]
        mapping = scalar_map(row)
        assert mapping is not None
        assert evaluate(top, bottom, mapping, n) == row.m
        assert evaluate(ONE, row.gamma, mapping, n) is None
        assert sub(scale(bottom, row.m), top) == row.gamma
        cls.append((row, n, mapping))
    for a, b in combinations(lines, 2):
        delta = a.m-b.m
        assert gcd(norm(a.gamma), delta) == 1
        assert sub(a.gamma, b.gamma) == scale(bottom, delta)
        counts["ideal pairs"] += 1

    # Use m+3 divided by m+1, then square. The second lift may include Gamma.
    numerator = add(top, scale(bottom, 3))
    denominator = add(top, bottom)
    cut = len(lines)//2
    defect = ONE
    for row in lines[:cut]:
        defect = multiply(defect, row.gamma)
    assert norm(defect) == prod(n for _, n, _ in cls[:cut])
    assert height(defect) > 0
    for i, (row, n, mapping) in enumerate(cls):
        assert gcd(row.m+1, n) == 1
        value = evaluate(numerator, denominator, mapping, n)
        assert value == (row.m+3)*pow(row.m+1, -1, n) % n
        altered = add(square(numerator), scale(row.gamma, 17))
        assert evaluate(altered, square(denominator), mapping, n) == value**2 % n
        altered = add(altered, defect)
        tt = evaluate(altered, square(denominator), mapping, n)
        assert (tt == value**2 % n) == (i < cut)
        assert all(a % n == 0 for a in multiply(defect, adjugate(row.gamma))) == (i < cut)
        counts["rational transitions"] += 2
    print("Sign, admissible, planted slots, defect coordinate bits, norm bits",
          line.sign, len(lines), cut, height(defect).bit_length(), norm(defect).bit_length())


def digit_controls(lines, counts):
    line = lines[0]
    y = 1 << (line.j+10)
    x = 1 << line.shift
    for u in (1, 2, y//4, y, y+1, 1+y//8):
        p = square((u, 0, 0, 0))
        low = centered(p, x)
        step = slope(low, line.sign)
        period = y//gcd(y, *step)
        digits = [row.reduce(p)[2] for row in lines]
        for i, j in combinations(range(len(lines)), 2):
            equal = digits[i] == digits[j]
            assert equal == ((lines[i].m-lines[j].m) % period == 0)
            counts["digit pairs"] += 1
            counts["reused"] += equal
        if u == 1+y//8:
            seq = [d[2] for d in digits]
            wraps = sum((b-a) != centered((2*line.sign*low[0],), y)[0]
                        for a, b in zip(seq, seq[1:]))
            counts["wraps"] += wraps
            assert wraps >= len(lines)//3


def odd_polynomial(row):
    high, p, t = row.coefficients()
    return fmpz_poly([-2**(2*row.j-1)-t*t, -2*p*t, high])


def odd_checks(lines, counts):
    common = 1
    values = []
    for row in lines:
        odd = int(odd_polynomial(row)(2**(row.shift-1)))
        assert odd & 1 and (row.candidate()[0]-1) == odd << (2*row.shift+3)
        common = lcm(common, odd)
        values.append(odd)
    for i, j in combinations(range(len(lines)), 2):
        lhs, rhs = lines[i], lines[j]
        _, p, t = lhs.coefficients()
        _, q, u = rhs.coefficients()
        result = 1
        for sign in (-1, 1):
            a = t+sign*u
            b = p+sign*q
            result *= 2*(a*a << (4*lhs.j))-(b*b << (2*lhs.j-1))-(t*b-p*a)**2
        assert result == int(odd_polynomial(lhs).resultant(odd_polynomial(rhs)))
        assert 0 < abs(result) < 2**(12*lhs.j+15)
        assert result % gcd(values[i], values[j]) == 0
        counts["resultants"] += 1
    print("Sign, number of odd parts, LCM bits, sum of individual bits",
          lines[0].sign, len(values), common.bit_length(), sum(n.bit_length() for n in values))


def seed_checks():
    n = 449
    counts = []
    for seed in (1, 3, 7, 21):
        exponent = 16*seed
        hits = sum(pow(2*pow(x, 4, n), exponent, n) == n-1 for x in range(1, n))
        assert hits*7 == 448*gcd(7, seed)
        counts.append(hits)
    assert pow(2, 16, n) != n-1 and pow(2, 112, n) == n-1
    print("Random-base hits in 448 units", counts)


def bounds():
    k = K_BITS
    j = 256
    targets = (4_725_323, 5_171_096)
    bits = 4*k+1
    for width in (25, 26):
        assert 2**width*bits < 12*2**(width+25)
    # A totally real number outside 0 and +/-1 has height greater than 1/4 bit.
    assert 3**6 > 4**4
    power = 2*k+2*j-2
    pair = 12*j+15
    batch = 53_800
    minimum = batch*power-comb(batch, 2)*pair
    print("Common odd LCM bit floor, single-path years at old scalar step",
          minimum, float((minimum-1)*SQUARE_SECONDS/(365*86400)))
    assert minimum >= 4_468_529_519_100
    signed = 9*j+12
    path = (4*k-1)*SQUARE_SECONDS+Q(signed, 1000)
    reserve = 75*86400+Q(2**26, 1000)
    room = 365*86400-reserve-2*path
    print("Scalar path days, signed corrections, remaining days, attempts",
          float(path/86400), signed, float(room/86400), (365*86400-reserve)//path-1)
    for trials in targets:
        years = (reserve+(trials+1)*path)/(365*86400)
        print("Trials, projected years, screening seconds per trial",
              trials, float(years), float(room/trials))
    assert targets[0]*bits > 12*((k+8)*1_575_000+k+10)+4
    print("Raw CRT bits lower, packed TB, covering-lift degree allowed",
          targets[0]*bits, targets[0]*bits/(8*10**12), 1_575_000)


def main():
    counts = Counter()
    wheel = prod(primes_through(127))
    for sign in (-1, 1):
        lines = [Line(48, 10, m, sign) for m in range(129, 256, 2)]
        good = [row for row in lines if gcd(row.candidate()[0], wheel) == 1
                and scalar_map(row) is not None]
        assert len(good) >= 4
        shared_lifts(good, counts)
        digit_controls(lines, counts)
        odd_checks(lines, counts)
    print("Checks", dict(counts))
    seed_checks()
    bounds()


if __name__ == "__main__":
    start = process_time()
    main()
    print("CPU", process_time()-start)

