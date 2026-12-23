"""Independent cone census and reconstruction from all modular roots of two."""

from collections import Counter
from math import gcd, isqrt, prod

from dyadic import LIMIT, SMALL, corrections, low_counts, scalar
from overlap_check import factor
from pell import height, inverse, predicted, triangular
from pell_rank import permutation
from reciprocal_check import power
from structure import primes_through
from theta_decode import Field


def direct_census():
    end = 1 << 18
    primes = primes_through(isqrt(end))
    ordinary, primitive, totals = Counter(), Counter(), Counter()
    for y in range(2, isqrt(end)+1, 2):
        for x in range(1, y, 2):
            value = 2*y*y-x*x
            if value < end:
                ordinary[value] += 1
                primitive[value] += gcd(x, y) == 1
    for value in range(7, end, 8):
        parts = factor(value, primes)
        assert predicted(parts, False) == ordinary[value]
        assert predicted(parts, True) == primitive[value]
        half_tau = prod(e+1 for _, e in parts)//2
        assert ordinary[value] % 2 == half_tau % 2
        assert primitive[value] % 2 == (len(parts) == 1)
        totals["values"] += 1
        totals["primes"] += parts == [(value, 1)]
        totals["ordinary odd"] += ordinary[value] % 2
        totals["primitive odd"] += primitive[value] % 2
    assert primitive[343] % 2 and ordinary[63] % 2 and not primitive[63]
    print("cone census", dict(totals), "points", ordinary.total(), primitive.total())


def prime_root(p):
    """Cipolla's algorithm for the fixed radicand two."""
    if pow(2, (p-1)//2, p) != 1:
        return None
    a = next(i for i in range(p) if pow(i*i-2, (p-1)//2, p) == p-1)
    delta = (a*a-2) % p
    u, v = 1, 0
    for bit in bin((p+1)//2)[2:]:
        u, v = (u*u+delta*v*v) % p, 2*u*v % p
        if bit == "1":
            u, v = (a*u+delta*v) % p, (u+a*v) % p
    assert v == 0 and u*u % p == 2
    return u


def roots(parts):
    result, modulus = [0], 1
    for p, exponent in parts:
        root = prime_root(p)
        if root is None:
            return []
        size = p
        for _ in range(1, exponent):
            correction = ((2-root*root)//size)*pow(2*root, -1, p) % p
            root += size*correction
            size *= p
        step = pow(modulus, -1, size)
        result = [a+modulus*((b-a)*step % size) for a in result for b in (root, -root)]
        modulus *= size
    return result


def recover_point(value, root):
    """Take gcd(value, root-sqrt(2)) in the norm-Euclidean ring."""
    a, b, c, d = value, 0, root, -1
    while c or d:
        norm = c*c-2*d*d
        u = (2*(a*c-2*b*d)+norm)//(2*norm)
        v = (2*(b*c-a*d)+norm)//(2*norm)
        a, b, c, d = c, d, a-c*u-2*d*v, b-c*v-d*u
        assert abs(c*c-2*d*d) < abs(norm)
    assert abs(a*a-2*b*b) == value
    if a*a > 2*b*b:
        a, b = a+2*b, a+b
    x, y = abs(a), abs(b)
    while x > y:
        x, y = abs(3*x-4*y), 3*y-2*x
    assert 0 < x < y and gcd(x, y) == 1 and 2*y*y-x*x == value
    assert (x-root*y) % value == 0 or (x+root*y) % value == 0
    return x, y


def block_controls():
    totals = Counter()
    field = Field(12)
    z = field.generator(65)
    primes = primes_through(isqrt(LIMIT << max(SMALL)))
    for n in SMALL:
        d = 1 << (n-3)
        lookup = permutation(d)
        for b in range(1, height(n, LIMIT)+1):
            assert inverse(b, n) == lookup[b*b % d]
            totals["Newton inverses"] += 1
        direct = []
        for b in range(1, height(n, LIMIT)+1):
            for a in range(b):
                k, remainder = divmod(b*b-a*(a+1)//2, d)
                if not remainder and k <= LIMIT:
                    direct.append((k, 2*a+1, 2*b))
        assert sorted(triangular(n, LIMIT)) == sorted(direct)
        ordinary = Counter(k for k, _, _ in direct)
        primitive = Counter(k for k, x, y in direct if gcd(x, y) == 1)
        tags = [0, 0]
        for k in range(1, LIMIT+1):
            value = (k << n)-1
            parts = factor(value, primes)
            actual = roots(parts)
            recovered = Counter(recover_point(value, root) for root in actual)
            expected = {(x, y) for h, x, y in direct if h == k and gcd(x, y) == 1}
            assert recovered == Counter({point: 2 for point in expected})
            assert primitive[k] % 2 == (parts == [(value, 1)])
            assert ordinary[k] == predicted(parts, False)
            for i, count in enumerate((ordinary[k], primitive[k])):
                if count % 2:
                    tags[i] ^= power(z, k-1, 12)
            totals["positions"] += 1
            totals["ordinary"] += ordinary[k]
            totals["primitive"] += primitive[k]
            totals["modular roots"] += len(actual)
            totals["ordinary false positives"] += ordinary[k] % 2 and len(parts) > 1
        for i, counts in enumerate((ordinary, primitive)):
            vector = [counts[k] for k in range(LIMIT+1)]
            assert scalar(field, z, vector, [0]*len(vector)) == tags[i]
        assert scalar(field, z, low_counts(n, LIMIT), corrections(n, LIMIT)) == tags[1]
    print("independent block comparisons", dict(totals))


if __name__ == "__main__":
    direct_census()
    block_controls()
