"""An Eisenstein involution on A = x² + 3u² + 12z² and its boundary."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_ternary_line import trial
from structure import primes_through


def positive(n):
    for z in range(1, isqrt((n-1)//12)+1, 2):
        x = isqrt(n-12*z*z)
        if x*x+12*z*z == n:
            yield x, z


def reflect(x, u):
    if (x-u) % 4:
        u = -u
    return abs(x-3*u)//2, abs(x+u)//2


def exceptional(p, v):
    # A generator of norm p, raised to the fifth power in Z[sqrt(-3)].
    (a, b), = positive(p)
    x, y = 1, 0
    for _ in range(5):
        x, y = a*x-6*b*y, 2*b*x+a*y
    x, z = abs(x), abs(y)//2
    assert x*x+12*z*z == p**5 and x % p and z % 2
    first, u = reflect(x, p*p*v)
    assert reflect(first, u) == (x, p*p*v)
    label = first*first+12*z*z
    assert u % p and label == p**4*(p+3*v*v)-3*u*u
    return first, u, z, label


def complete():
    p, v = 37, 1
    B = p+3*v*v
    A = p**4*B
    H = B//8
    x0, u0, z0, label = exceptional(p, v)
    counts = Counter()
    boundary = Counter()
    for u in range(1, isqrt(A//3)+1, 2):
        n = A-3*u*u
        points = list(positive(n))
        counts["rows"] += 1
        counts["triples"] += len(points)
        if u % p:
            counts["primitive triples"] += len(points)
        if u % H == 0:
            assert gcd(H, n//H) == 1 and n//H % 3 == H % 3 == 2
            assert len(points) % 2 == 0
            counts["zero rows"] += 1
            counts["primitive zero rows"] += u % p != 0
        if u == u0:
            assert (x0, z0) in points
            counts["rotated row size"] = len(points)
        for x, z in points:
            first, other = reflect(x, u)
            assert first*first+3*other*other+12*z*z == A
            assert first % 2 and other % 2 and (first, other) != (x, u)
            assert reflect(first, other) == (x, u)
            if u % p == 0 and other % p:
                assert x % p
                boundary[u] += 1
    assert {u: c for u, c in boundary.items() if c % 2} == {p*p*v: 1}
    assert counts["primitive triples"] % 2 == 1
    print("Full example", label, dict(counts), "crossing fibers, edges", len(boundary), boundary.total())


def witness(n, primes):
    for q in primes:
        if n % q:
            continue
        cofactor = n
        while cofactor % q == 0:
            cofactor //= q
        power = n//cofactor
        if isqrt(power)**2 != power and isqrt(cofactor)**2 != cofactor:
            return power, cofactor
    return None


def band():
    v = 49
    assert v % 24 == 1 and v % 7 == 0 and (3+9*v*v) % 5 in (2, 3)
    counts = Counter()
    primes = primes_through(65536)
    first_example = None
    for a in (19, 21, 23, 25, 27):
        X = 3**(3*a-1)
        W = 3**((a+1)//2)*35
        for p in range(3781, 3**((3*a+3)//5), 5040):
            if not 24**5*X < 25**5*p**5 or 50**5*p**5 >= 49**5*X:
                continue
            if not trial(p):
                continue
            assert p % 315 == 1 and p % 16 == 5 and 3*v*v < p
            counts["primes"] += 1
            x, u, z, n = exceptional(p, v)
            assert n % 24 == 13 and gcd(n, 35) == 1
            if not X//2 < n < X:
                continue
            counts["in band"] += 1
            counts["on square step"] += n % (W*W//49) == 1 and n % 49 == 2
            factors = witness(n, primes)
            if factors:
                counts["certified even"] += 1
                if first_example is None:
                    first_example = a, p, x, u, z, n, factors
    assert first_example is not None
    print("Band", dict(counts), "first witness", first_example)


if __name__ == "__main__":
    complete()
    band()
