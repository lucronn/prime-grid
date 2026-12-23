"""One-target pointwise circle filters with a wheel and primitive pairs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpz, nmod_mat, nmod_poly


def physical():
    # U >= 2^u. On the squared line floor(sqrt(U)) >= 2^floor(u/2).
    u = 166_096_403-6-2*41_943_040-3_157_899
    assert u == 79_052_418
    size = 166_596_420+41_943_040+2
    assert 10_000_000 > 3*2**21 and 21*10_000_000 > size
    # The product of all p/(p-1) is at most the number of primes plus one.
    penalty = 10_000_000+24
    assert 10_000_001 < 2**24
    assert u-penalty > 69_000_000 and u//2-penalty-1 > 29_000_000
    print("Step exponent, exact and leakage exponents", u, u-penalty, u//2-penalty-1)


def circle():
    total = primes = checks = 0
    for b in range(4, 97, 2):
        x = b*b
        n = x*x+1
        if n % 17 == 0:
            continue
        total += 1
        points = primitive = divisors = 0
        for a in range(1, x+1):
            divisors += int(n % a == 0)
            c = isqrt(n-a*a)
            if c*c+a*a == n:
                points += 1
                primitive += gcd(a, c) == 1
            checks += 1
        prime = bool(fmpz(n).is_prime())
        assert points == 2*divisors and (points == 2) == prime
        assert (primitive == 2) == prime
        primes += prime
    print("Circle survivors, primes, positive abscissas", total, primes, checks)


def offset(x, h, step, t):
    z = step*t
    return z*((1+h*h)*z-2*(x-h))


def v2(x):
    assert x != 0
    return (x & -x).bit_length()-1


def lines():
    checked = excluded = pairs = 0
    rows = []
    for d, v, exponent, wheel in product(range(5, 98, 2), range(1, 5),
                                         (2, 4), (3, 15, 105)):
        if d % 3 == 0:
            continue
        x = (1 << v)*d**exponent
        if gcd(x*x+1, wheel) > 1:
            continue
        h = 3 << v
        step = (4 << v)*wheel
        length = x//(4*h*step)
        primitive = set()
        for t in range(1, min(128, length)+1):
            a, b = x-step*t, 1+h*step*t
            assert 1 < b < a < x and a % 2 == 0 and b % 2 == 1
            diff = a*a+b*b-x*x-1
            assert diff == offset(x, h, step, t) and diff
            assert diff % (wheel << (2*v)) == 0
            assert v2(x*x-a*a) == v2(b*b-1)
            common = gcd(a, b)
            assert common == gcd(a, 1+h*x) and gcd(common, step) == 1
            checked += 1
            if common == 1:
                primitive.add(t)
            else:
                excluded += 1
        if length < 121:
            continue
        rows.append((x, h, step, primitive))
        for i, j in combinations(range(12), 2):
            for t in (j-i, (j-i)**2):
                assert (t in primitive) == (gcd(x-step*t, 1+h*step*t) == 1)
                pairs += 1
    assert excluded and len(rows) > 5
    print("Interior positions, primitive deletions, pair checks", checked, excluded, pairs)
    return rows


def independent_sets():
    checked = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23):
        for c, power in product(range(1, p), (1, 2)):
            roots = [j for j in range(p) if pow(j, power, p) == c]
            if not roots:
                continue
            r = roots[0]
            allowed = {(2*j*r) % p for j in range((p-1)//2)}
            assert len(allowed) == (p-1)//2
            assert all(a == b or pow((a-b) % p, power, p) != c
                       for a in allowed for b in allowed)
            hits = [sum((i-s) % p in allowed for s in range(p)) for i in range(12)]
            assert hits == [len(allowed)]*12
            checked += 1
    print("Independent-set cycles", checked)


def periodic(rows):
    tested = signed = overlaps = 0
    for x, h, step, primitive in rows[::max(1, len(rows)//12)]:
        offsets = [offset(x, h, step, j) for j in range(1, 122) if j in primitive]
        for m in (11, 13, 17, 19, 23):
            counts = Counter(k % m for k in offsets)
            if not counts[0] or len(counts) == 1:
                continue
            other = next(j for j in counts if j)
            values = {0: Fraction(1), other: -Fraction(counts[0], counts[other])}
            leaks = [values.get(k % m, 0) for k in offsets]
            assert sum(leaks) == 0 and sum(map(abs, leaks)) >= 2
            signed += 1
        for field, periods, power in product((2, 3, 101), ((2, 3), (4, 6), (3, 6, 9)), (1, 2)):
            z = nmod_poly([0, 1], field)
            poly = nmod_poly([1], field)
            for m in periods:
                term = z**m-1
                poly = poly*(term//poly.gcd(term))
            overlaps += poly.degree() < sum(periods)

            def sequence(t):
                k = offset(x, h, step, t**power)
                return sum((-1)**i*((k % m)**2+1) for i, m in enumerate(periods))

            matrix = [[sequence(i-j) % field for j in range(20)] for i in range(20)]
            assert nmod_mat(matrix, field).rank() <= poly.degree()
            tested += 1
    assert signed and overlaps
    print("Signed rank tests, polynomial overlaps, signed leakage examples",
          tested, overlaps, signed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    physical()
    circle()
    independent_sets()
    periodic(lines())
