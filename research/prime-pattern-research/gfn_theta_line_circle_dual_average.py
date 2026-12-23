"""Finite checks for a sparse reader using averaged odd Fourier rows."""

from cmath import exp
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, pi, prod, sqrt

from gfn_theta_line_circle_sparse import conic


@cache
def prime_rows(d, slope, p):
    """Direct sums over every frequency. A row is indexed by d*h-slope*k."""
    points = conic(d, slope, p)
    roots = [exp(2j*pi*i/p) for i in range(p)]
    powers = {}
    rows = [0.0]*p
    for h in range(p):
        for k in range(p):
            total = sum(roots[(h*u+k*m) % p] for u, m in points)
            powers[h, k] = abs(total)**2
            rows[(d*h-slope*k) % p] += abs(total)**2/p
    assert len(points) <= p+1
    for z, row in enumerate(rows):
        predicted = len(points)
        if d % p:
            phase = 2*z*pow(d, -1, p)
            predicted += sum(roots[(phase*u) % p] for u, _ in points if u)
        assert abs(predicted-row) < 1e-8
    assert sum(row**2 for row in rows) <= p*((p+1)**2+2*(p+1))+1e-7
    assert max(rows) <= 2*(p+1)+1e-8
    return powers, rows


def local_checks():
    counts = Counter()
    for d, slope in ((1, 0), (2, 0), (7, 3), (14, 4), (17, 6), (34, 6), (23, 5)):
        for p in (5, 7, 11, 13, 17, 23):
            powers, rows = prime_rows(d, slope, p)
            counts["frequencies"] += len(powers)
            counts["rows"] += p
            counts["shared"] += p*(d % p == 0)
            counts["flat fails"] += sum(abs(row-sum(rows)/p) > 1e-8 for row in rows)
    assert all(counts.values())
    print("Prime tables", dict(counts))


def dual_checks():
    counts = Counter()
    cases = (
        (1, 0, 16, (5, 7), 4, 6),
        (2, 0, 16, (5, 7), 7, 10),
        (7, 3, 32, (5, 7), 5, 18),
        (14, 4, 16, (5, 7), 6, 15),
        (23, 5, 64, (5, 23), 9, 26),
    )
    for d, slope, binary, primes, a, c in cases:
        odd = prod(primes)
        table = conic(d, slope, odd)
        roots = [exp(2j*pi*i/odd) for i in range(odd)]
        tables = {p: prime_rows(d, slope, p) for p in primes}
        divisor = gcd(d, slope)
        g = 1
        while g <= binary:
            # Enumerate the dual box directly in the original h,k coordinates.
            rows = Counter()
            sums = Counter()
            for k in range(-(d*c//g), d*c//g+1):
                left = -((a-g*slope*k)//(g*d))
                right = (a+g*slope*k)//(g*d)
                for h in range(left, right+1):
                    z = d*h-slope*k
                    assert g*abs(z) <= a
                    if h == k == 0:
                        continue
                    rows[z] += 1
                    value = prod(tables[p][0][(h*g*pow(binary*odd//p, -1, p)) % p,
                                               (k*g*pow(binary*odd//p, -1, p)) % p]
                                 for p in primes)
                    sums[z] += sqrt(value)
                    if rows[z] == 1:
                        scalar = g*pow(binary, -1, odd)
                        direct = sum(roots[(scalar*(h*u+k*m)) % odd] for u, m in table)
                        assert abs(abs(direct)**2-value) < 1e-6
                        counts["CRT"] += 1
            if rows:
                assert g <= 2*c
            for z, size in rows.items():
                assert z % divisor == 0 and g*size <= 6*c
                mean = prod(tables[p][1][(z*g*pow(binary*odd//p, -1, p)) % p]
                            for p in primes)
                visits = size+(z == 0)
                assert sums[z]**2 <= visits*(visits+odd)*mean+1e-5
                counts["incomplete"] += visits % odd != 0
                counts["zero matters"] += z == 0 and sums[z] > 1e-8
                counts["pairs"] += size
            counts["empty"] += not rows
            g *= 2
    assert all(counts.values())
    print("Dual boxes", dict(counts))


def table_rounding():
    # Use exact comparisons of L^3*d with Z^2 instead of real cube roots.
    counts = Counter()
    for binary, primes in ((8, (5, 7)), (16, (5, 7, 11)), (64, (5, 7, 11, 13))):
        for target in (1, 75, 300, 40_000, 1_000_000, 10**10):
            for d in range(1, 37):
                first = second = 1
                for p in primes:
                    if (binary*first*second)**3*d >= target**2:
                        break
                    first, second = sorted((first*p, second))
                level = binary*first*second
                assert second <= max(primes)*first
                if level == binary:
                    counts["lower"] += 1
                else:
                    assert level**3*d < max(primes)**3*target**2
                if level**3*d < target**2:
                    assert level == binary*prod(primes)
                    counts["upper"] += 1
                if binary < level < binary*prod(primes):
                    counts["interior"] += 1
    assert all(counts.values())
    print("Modulus rounding", dict(counts))


def exponents():
    x, s, base = 166_096_418, 112_000_000, 54_500_000
    p_lo, p_hi, count = 48_402_916, 48_402_919, 2_063_687
    assert 1+2*x+1 < 2**29 and count+1 < 2**22 and s+1 < 2**27
    # The sharper 28-bit harmonic exponent uses ln(2) < 0.7.
    assert 10+7*(2*x+1) < 10*2**28
    assert count*25+2*25+2*x+1-p_lo < 25*13_416_000
    assert x-base < s
    # Common reference denominator, then a separate progression-only check.
    reference = 171_699_999-(7_355_254+6*26)
    assert 332_192_808-26-s-p_hi-4 >= 171_789_859
    assert 39_000_000**4 < 2**101
    coarse = 171_789_858-292_992*101//4
    assert coarse >= reference
    for log_t, starts in ((86_000_000, reference), (86_050_000, coarse)):
        def weighted(q):
            return Fraction((q-1)*log_t+28*2**q, q)

        costs = {
            "clipped main": 2*x-base-s-p_lo+weighted(2),
            "balanced": Fraction(2*x-base, 3)+weighted(6),
            "binary floor": s//2+13_416_000+log_t,
            "partial rows": Fraction(x, 2)+Fraction(p_hi, 4)+weighted(4),
            "zero row": x+Fraction(count-s, 2)+weighted(2),
        }
        net = max(costs.values())+160+3+23+65_536-starts
        assert net < -47_000
        print("Log2 cap, conditional starts, panel probability upper exponent",
              log_t, starts, net)
        print("Five exponents before constants", costs)


if __name__ == "__main__":
    local_checks()
    dual_checks()
    table_rounding()
    exponents()
