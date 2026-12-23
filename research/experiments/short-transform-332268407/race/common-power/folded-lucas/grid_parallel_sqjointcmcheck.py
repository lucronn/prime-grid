"""Stress-test the signed Gaussian circle sum by direct enumeration."""
from itertools import product
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz


def weight(x, y):
    chi12 = (0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1)[x % 12]
    chi3 = (0, 1, -1)[y % 3]
    return chi12*chi3*y


def prime_limit(p):
    return (p*p+4)*(p*p+36)


def square_limit(p):
    return (p*p+36)*(p*p+144)*(4*p*p+1)


def odd_limit(m):
    return (16*m*m+1)*(m*m+4)**2


def exhaustive(p, exponent, limit):
    m = p**exponent
    candidates = {}
    for y in range(4*m, isqrt(limit)+1, 4*m):
        if y % 3:
            for x in range(1, isqrt(limit-y*y)+1, 2):
                if x % 3 and gcd(x, y) == 1:
                    candidates[x*x+y*y] = [0, 0]
    # Count all circles, including nonprimitive points and other Y residues.
    for y in range(4, isqrt(limit)+1, 4):
        if y % 3:
            for x in range(1, isqrt(limit-y*y)+1, 2):
                row = candidates.get(x*x+y*y)
                if row is not None:
                    row[0] += 1
                    row[1] += weight(x, y)
    primes = 0
    raw_controls = 0
    odd_controls = 0
    exceptions = []
    for n, (count, score) in candidates.items():
        assert n % 24 == 17 and count > 0
        prime = bool(fmpz(n).is_prime())
        primes += prime
        if exponent <= 2:
            threshold = prime_limit(p) if exponent == 1 else square_limit(p)
            if n < threshold:
                raw_controls += 1
                assert (score % m == 0) == prime
        if gcd(count, 2*p) == 1 and n < odd_limit(m):
            odd_controls += 1
            assert (score % m == 0) == prime
        if score % m == 0 and not prime:
            exceptions.append(n)
    print("M, cutoff, labels, primes, raw controls, odd controls, first false hit",
          m, limit, len(candidates), primes, raw_controls, odd_controls,
          min(exceptions, default=None))
    return min(exceptions, default=None)


def endpoint(m, n, x, y, expected):
    assert n == x*x+y*y and n % 24 == 17 and gcd(x, y) == 1 and y % m == 0
    assert not fmpz(n).is_prime()
    points = []
    for v in range(4, isqrt(n)+1, 4):
        u = isqrt(n-v*v)
        if u*u+v*v == n:
            points.append((u, v))
    score = sum(weight(*point) for point in points)
    assert (len(points), score) == expected and score % m == 0
    print("Composite at threshold, M, n, count, score", m, n, len(points), score)


def cube_counterexample():
    p = 127
    m = p**3
    norms = (p*p+12**2, p*p+1140**2, 95**2+(8*p)**2)
    assert len(set(norms)) == 3 and all(fmpz(q).is_prime() for q in norms)
    n = norms[0]*norms[1]*norms[2]
    assert n % 24 == 17 and n < m**3 and not fmpz(n).is_prime()
    # Three distinct split primes give four points after sign normalization.
    points = set()
    for b, c in product((12, -12), (1140, -1140)):
        x = abs((p*p-b*c)*95-(b+c)*8*p*p)
        y = abs((p*p-b*c)*8*p+(b+c)*95*p)
        assert x*x+y*y == n and gcd(x, y) == 1
        points.add((x, y))
    assert len(points) == 4 and (148_412_209, 8*m) in points
    assert sum(weight(*point) for point in points) == -32*m
    print("Cube counterexample, M, n, count, score", m, n, len(points), -32*m)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    exhaustive(7, 1, 1_000_000)
    assert exhaustive(31, 1, 1_000_000) == prime_limit(31)
    exhaustive(127, 1, 2_100_000)
    assert exhaustive(7, 2, 5_900_000) == square_limit(7)
    exhaustive(7, 3, 5_900_000)
    endpoint(31, prime_limit(31), 949, 248, (4, -1736))
    endpoint(49, square_limit(7), 1787, 196, (8, -6272))
    endpoint(31, odd_limit(31), 16333, 118544, (9, 4092))
    cube_counterexample()
    print("CPU seconds", round(process_time()-start, 3))
