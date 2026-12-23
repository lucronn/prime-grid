"""Exact real-cone directions, wheel projections and physical exponent margins."""

from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod


def edges(a, c, order):
    """Return the left and right mediants using modular inverses."""
    if a == 1:
        return ((0, 1), (1, order+1)) if c == 0 else ((order, order+1), (1, 1))
    prev = order-(order-pow(c, -1, a)) % a
    after = order-(order+pow(c, -1, a)) % a
    return ((c+(prev*c-1)//a, a+prev), (c+(after*c+1)//a, a+after))


def owns(x, y, bounds, strict=False):
    (l, m), (r, s) = bounds
    return l*x < 2*m*y and (2*s*y < r*x if strict else 2*s*y <= r*x)


def check_edges():
    comparisons = ties = 0
    for order in (1, 2, 4, 7, 13, 20):
        fractions = sorted(F(c, a) for a in range(1, order+1)
                           for c in range(a+1) if gcd(a, c) == 1)
        for j, f in enumerate(fractions):
            a, c = f.denominator, f.numerator
            bounds = edges(a, c, order)
            for idx, step in enumerate((-1, 1)):
                if 0 <= j+step < len(fractions):
                    other = fractions[j+step]
                    expected = F(c+other.numerator, a+other.denominator)
                else:
                    expected = f
                assert F(*bounds[idx]) == expected
                if idx and f != 1:
                    assert owns(2*expected.denominator, expected.numerator, bounds)
                    assert not owns(2*expected.denominator, expected.numerator, bounds, True)
                    ties += 1
            for p in range(1, 88):
                if owns(178, p, bounds):
                    assert abs(a*p-89*c)*order <= 89
                    comparisons += 1
    assert comparisons == 6*87
    print("Slope assignments, tied mediants", comparisons, ties)


def projections(delta, modulus, squares):
    return [u for u in range(modulus) if (2*u*u-delta) % modulus in squares]


def check_local():
    singular = inert = cases = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        squares = {i*i % p for i in range(p)}
        chi = 1 if 2 in squares else -1
        for d in range(p):
            allowed = projections(d, p, squares)
            if d == 0:
                assert len(allowed) == (p if chi == 1 else 1)
                singular += chi == 1
            else:
                delta_chi = 1 if 2*d % p in squares else -1
                assert 2*len(allowed) == p+1+delta_chi-chi
                inert += 2*len(allowed) > p+1
            cases += 1
    assert singular and inert
    print("Prime rows, full singular rows, above half-plus", cases, singular, inert)


def successors(low, high, modulus, allowed):
    start, first = divmod(low, modulus)
    stop, last = divmod(high, modulus)
    for block in range(start, stop+1):
        left = bisect_left(allowed, first) if block == start else 0
        right = bisect_right(allowed, last) if block == stop else len(allowed)
        for j in range(left, right):
            yield block*modulus+allowed[j]


def check_lists():
    cases = 0
    for modulus in (5, 35, 77):
        squares = {j*j % modulus for j in range(modulus)}
        for d in range(modulus):
            allowed = projections(d, modulus, squares)
            for lo, length in product((-modulus-1, -3, 0, 1, 2*modulus),
                                      (-1, 0, 1, modulus-1, 3*modulus)):
                direct = [u for u in range(lo, lo+length+1) if (2*u*u-d) % modulus in squares]
                assert list(successors(lo, lo+length, modulus, allowed)) == direct
                cases += 1
    print("Clipped and wrapped lists", cases)


def residue_pairs(primes):
    """Stream the two coordinates in a prescribed discriminant class."""
    modulus = prod(primes)
    local = []
    for p in primes:
        groups = [[] for _ in range(p)]
        multiplier = modulus//p*pow(modulus//p, -1, p)
        for r, t in product(range(p), repeat=2):
            groups[(2*r*r-t*t) % p].append((multiplier*r, multiplier*t))
        local.append(groups)
    for d in range(modulus):
        choices = [groups[d % p] for p, groups in zip(primes, local)]
        pairs = ((sum(x for x, _ in pair) % modulus, sum(y for _, y in pair) % modulus)
                 for pair in product(*choices))
        yield d, pairs


def directions(order, modulus):
    primes = [p for p in (5, 7, 11) if modulus % p == 0]
    assert prod(primes) == modulus
    squares = {j*j % modulus for j in range(modulus)}
    for d, group in residue_pairs(primes):
        allowed = projections(d, modulus, squares)
        for r, t in group:
            assert (2*r*r-t*t) % modulus == d
            for a in range(r or modulus, order+1, modulus):
                for c in range(t, a+1, modulus):
                    if gcd(a, c) == 1:
                        yield a, c, edges(a, c, order), allowed


def check_classes():
    total = 0
    for primes in ([5], [5, 7], [7, 11]):
        modulus = prod(primes)
        for d, pairs in residue_pairs(primes):
            found = list(pairs)
            assert all((2*r*r-t*t) % modulus == d for r, t in found)
            assert len(found) == len(set(found))
            total += len(found)
    assert total == 5**2+35**2+77**2
    print("CRT direction residue pairs", total)


def sign(x, y):
    return (-1)**((x//2+y//2) % 2)


def scan(n, order, modulus, prepared):
    points = set()
    trials = failures = negative = missed = 0
    height = isqrt(n)+1
    for a, c, bounds, allowed in prepared:
        delta = 2*a*a-c*c
        target = delta*n
        denominator = a*order**2
        low = isqrt((target-1)//2)+1
        high = (isqrt(target*denominator**2//2)+height)//denominator
        for u in successors(low, high, modulus, allowed):
            trials += 1
            value = 2*u*u-target
            v0 = isqrt(value)
            if v0*v0 != value:
                failures += 1
                continue
            for v in {v0, -v0}:
                x, rem = divmod(2*a*u+c*v, delta)
                y, other = divmod(c*u+a*v, delta)
                if rem or other or not 0 < 2*y < x or not owns(x, y, bounds):
                    continue
                assert x*x-2*y*y == n and not y % 2 and x % 2
                assert (x, y) not in points and abs(v)*order <= x
                missed += 2*u*u != target
                negative += v < 0
                points.add((x, y))
    return points, trials, failures, negative, missed


def check_scan():
    totals = [0]*5
    for modulus, shift, order in ((5, 5, 3), (5, 7, 7), (35, 7, 11), (35, 9, 19)):
        base = modulus << shift
        start = 1 if base % 3 == 1 else 5
        prepared = list(directions(order, modulus))
        assert len(prepared) == sum(gcd(a, c) == 1 for a in range(1, order+1)
                                    for c in range(a+1))
        for j, i in product(range(3), range(16)):
            n = 1+base*(start+6*j)*(1+3*i)
            actual, trials, failures, negative, missed = scan(n, order, modulus, prepared)
            direct = set()
            for y in range(2, isqrt(n//2)+1, 2):
                x = isqrt(n+2*y*y)
                if 2*y < x and x*x-2*y*y == n:
                    direct.add((x, y))
            assert direct == actual
            gaussian = sum((-1)**b for b in range(1, isqrt(n//16)+1)
                           if isqrt(n-16*b*b)**2 == n-16*b*b)
            assert gaussian == sum(sign(x, y) for x, y in actual)
            for k, v in enumerate((len(actual), trials, failures, negative, missed)):
                totals[k] += v
    assert all(totals)
    print("192 norms, points, trials, nonsquares, lost negative/center-only", *totals)


def physical():
    r, width, log_p, count = 54677610, 166096418, 48402919, 2063687
    lower = 2+224000000+log_p-3-3*F(332192835, 2)
    upper = 4+224000000+log_p+50+r-3*F(332192808, 2)
    assert -226000000 < lower < upper < -171000000
    assert 113000000-171700000 < -58000000-8
    assert (52000000-171000000)//2 < -58000000-8
    assert 52000000 < 2**26 and log_p < 51000000-100
    assert 19**9 < 2**39 and 19**6 < 2**26
    assert r+1 < 2**26 and 2*count+26 < r
    assert width-count+66+1 < 3*r-30
    assert 2*log_p < 2*r and 2*r+23+3 < 109355250
    print("Derivative log bounds, direction exponent, gain bits",
          lower, upper, 2*r+23, 110730951-109355250)


if __name__ == "__main__":
    check_edges()
    check_local()
    check_lists()
    check_classes()
    check_scan()
    physical()
