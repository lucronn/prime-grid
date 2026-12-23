"""Check complete ray-class witnesses for signed quartic Euler powers."""

from collections import Counter
from itertools import permutations, product
from math import gcd, isqrt


ONE = (1, 0, 0, 0)
SOURCE = (1, 3, 1, 0)
GAPS = range(1, 6)
LOW = 83_048_202
HIGH = 84_096_777


def rows():
    return [(v, sign) for v in range(-239, 240)
            if v not in (-3, -2, -1, 0, 2)
            for sign in (-1, 1) if (v+sign) % 3 != 1]


def multiply(x, y, v, t, modulus=None):
    """Multiply in the power basis of the quartic order."""
    poly = [0] * 7
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            poly[i+j] += a*b
    for k in range(6, 3, -1):
        poly[k-1] -= t*poly[k]
        poly[k-2] -= v*poly[k]
        poly[k-4] -= poly[k]
    if modulus is None:
        return tuple(poly[:4])
    return tuple(c % modulus for c in poly[:4])


def power(x, k, v, t, modulus):
    out = ONE
    for _ in range(k):
        out = multiply(out, x, v, t, modulus)
    return out


def norm(x, v, t):
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    matrix = [multiply(x, e, v, t) for e in basis]
    total = 0
    for perm in permutations(range(4)):
        term = 1
        for i, j in enumerate(perm):
            term *= matrix[i][j]
            if sum(k > j for k in perm[:i]) % 2:
                term = -term
        total += term
    return total


def field_checks(panel):
    physical = {(v, t) for v, _ in panel for t in (-1, 1)}
    assert len(panel) == 633 and len(physical) == 948
    # The cubic resolvent can only have a root z with z²=3 or 5.
    assert all(k != isqrt(k)**2 for k in (3, 5))
    disc = {}
    for v, t in sorted(physical):
        assert all(2+t*z+v != 0 for z in (-1, 1))
        d = 16*v**4-4*v**3-128*v**2+144*v+229
        assert norm((0, 2*v, 3*t, 4), v, t) == d
        assert d > 0 and d % 4 == 1 and isqrt(d)**2 != d
        disc[v] = d
    assert max(disc.values()) < 5*2**34
    print("signed rows by v parity", Counter(v % 2 for v, _ in panel))
    print("fields, both signs, discriminant range, index upper",
          len(disc), len(physical), min(disc.values()), max(disc.values()),
          isqrt(max(disc.values())//5))

    stats = Counter()
    shapes = {(v % 4, t % 4) for v, t in physical}
    for v, t in sorted(shapes):
        r = 7 if v % 2 else 15
        units = set()
        for x in product(range(4), repeat=4):
            unit = norm(x, v, t) % 2
            assert (power(x, r, v, t, 2) == ONE) == bool(unit)
            assert (power(x, 2*r, v, t, 4) == ONE) == bool(unit)
            if unit:
                units.add(tuple(z % 2 for z in x))
            stats[v % 2, unit] += 1
        assert len(units) == r
    print("mod-four shapes, counts by parity and unit", len(shapes), stats)
    for h, expected in ((76, (11, 10)), (HIGH+11, (31, 30))):
        limits = tuple((2*r*h).bit_length()-1 for r in (15, 7))
        assert limits == expected
        print("height bound, max gaps even/odd v", h, limits)


def twist_checks():
    # Each affine action sends xi to xi^a and the chosen root to xi^(2v)*root.
    counts = Counter()
    for s in GAPS:
        m = 2 << s
        for u in range(m):
            for a in range(1, 2*m, 2):
                for v in range(m):
                    tau_sigma = (2*u-2*v) % (2*m)
                    sigma_tau = (2*v+2*a*u) % (2*m)
                    commute = tau_sigma == sigma_tau
                    ratio = (a*u+2*v-u) % (2*m)
                    assert (ratio in (0, m)) == commute
                    counts[commute, ratio == m] += 1
    assert all(counts[key] for key in ((False, False), (True, False), (True, True)))
    print("affine action, by commute and negative sign", counts)


def primes_below(limit):
    sieve = bytearray([1])*limit
    for p in range(2, isqrt(limit-1)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes(len(range(p*p, limit, p)))
    return [p for p in range(2, limit) if sieve[p]]


def endpoint_checks(panel):
    primes = primes_below(2**17)
    bases = [p for p in primes if p <= 61]
    labels, equalities, endpoints, examples = Counter(), 0, Counter(), {}
    for a in range(5, 9):
        X = 2**a
        for v, sign in panel:
            t = sign*(-1)**a
            n = X**4+t*X**3+v*X**2+1
            assert 2**17 < n < 2**34
            prime = True
            for p in primes:
                if p*p > n:
                    break
                if n % p == 0:
                    prime = False
                    break
            labels[prime] += 1
            c = (X**2+3*X+1)*pow(2, -1, n) % n
            ordinary = pow(c, (n-1)//2, n)
            endpoints[prime, ordinary == n-1] += 1
            poly = SOURCE
            for s in GAPS:
                q = 2**s
                assert (n-1) % (4*q) == 0
                e = (n-1)//(2*q)
                poly = multiply(poly, poly, v, t)
                numerator = sum(z*X**j for j, z in enumerate(poly))
                base = numerator*pow(2, -q, n) % n
                assert base == pow(c, q, n)
                for b in (base, -base):
                    assert pow(b, e, n) == ordinary
                    equalities += 1
                if prime and s not in examples:
                    for b in bases:
                        if pow(b, e, n) == n-1:
                            examples[s] = (a, v, t, n, b)
                            break
    assert labels[True] and labels[False] and endpoints[True, True]
    assert set(examples) == set(GAPS)
    print("toy labels by primality, prime and ordinary pass", labels, endpoints)
    print("signed equalities and isolated passes by gap", equalities, examples)
    assert pow(-(2**2), 3, 13) != pow(2, 6, 13)
    print("free fraction and percent", 31/(4*LOW-1), 3100/(4*LOW-1))


def torsion_checks():
    denominator = (0, 0, 2, 0)
    stats = Counter()
    for v, t in product((-239, 1, 59, 94), (-1, 1)):
        for numerator in (SOURCE, denominator, (0, 0, -2, 0)):
            left = right = ONE
            for k in range(1, 10):
                left = multiply(left, numerator, v, t)
                right = multiply(right, denominator, v, t)
                diff = tuple(x-y for x, y in zip(left, right))
                determinant = norm(diff, v, t)
                assert abs(determinant) <= 2**(4*(1+7*k))
                for a in (8, 16, 32, 64, 128):
                    X = 2**a
                    n = X**4+t*X**3+v*X**2+1
                    assert n > 2**(4*a-1)
                    w = sum(z*X**i for i, z in enumerate(numerator))
                    w = w*pow(2*X**2, -1, n) % n
                    match = pow(w, k, n) == 1
                    small = 4*(1+7*k) < 4*a-1
                    if match:
                        assert determinant % n == 0
                        if small:
                            assert not determinant and w in (1, n-1)
                    stats[small, match] += 1
    # At X=4, t=1, v=-19 the value is 17 and 4 has order four.
    n = 4**4+4**3-19*4**2+1
    assert gcd(4, n) == 1 and 4**2 % n == n-1
    assert pow(4, 4, n) == 1 and 4**4 != 1
    bound = (LOW-2)//76
    assert 4*(76*bound+1) < 4*LOW-1
    print("torsion cases by inside bound and equality, physical limit", stats, bound)


if __name__ == "__main__":
    panel = rows()
    field_checks(panel)
    twist_checks()
    endpoint_checks(panel)
    torsion_checks()
