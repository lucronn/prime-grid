"""Two shared prime selectors from traces of roots of unity, at reduced size."""
from collections import Counter
from itertools import product
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, fmpz_poly

X = fmpz_poly([0, 1])


def parameters():
    s, steps = 83_066_151, 1157
    M = 332_192_807
    # Factor all possible powers of two out of the multiplier of B.
    cases = [(M + v, 30 - v) for v in range(30)] + [(M + 1, 31)]
    for m, bits in cases:
        h = 4*s - m
        assert 0 <= h <= s
        assert h >= 6 + (2*steps + 1)*bits
        assert steps*(h-1-2*bits) >= m-3*s+bits+2
    assert M % 3 == 2 and (2**30+1) % 6 == 5
    t = M+32
    r = s + (t-1).bit_length() - 1
    assert r <= M and 1 << (r-s+1) >= t
    assert 2*(2**30+1+6*(2**27-1)) < 1 << 32
    assert 2+3*(2**28-1) < 1 << 30
    print("s, r, word length, norm steps", s, r, t, r-2)


def representatives(t):
    """Normalize sign, remove powers of X and pair f(X) with ±f(−X)."""
    yield fmpz_poly([1])
    for degree in range(1, t):
        for constant in (-1, 1):
            for interior in product((-1, 0, 1), repeat=degree-1):
                coeffs = (constant,) + interior + (1,)
                reflected = tuple((-1)**(degree-j)*c for j, c in enumerate(coeffs))
                if coeffs <= reflected:
                    yield fmpz_poly(list(coeffs))


def folded(f, r, modulus):
    """Pair the two traces x and −x above y = x²−2."""
    for _ in range(r-2):
        coeffs = f.coeffs()
        even = fmpz_poly(coeffs[::2])(X+2)
        odd = fmpz_poly(coeffs[1::2])(X+2)
        f = (even*even - (X+2)*odd*odd) % modulus
    return int(f[0]) % modulus


def linear(r, t, modulus):
    value = 1
    for a in range(1, 1 << (t-1)):
        x = a
        for _ in range(r-2):
            x = (x*x-2) % modulus
        value = value*x % modulus
    return value


def direct_collisions(p, t, r):
    """At every prime trace, exhibit two distinct binary words of equal value."""
    roots = []
    for x in range(p):
        y = x
        for _ in range(r-2):
            y = (y*y-2) % p
        if y == 0:
            roots.append(x)
    assert len(roots) == 1 << (r-2)
    for x in roots:
        values = {0}
        for j in range(t):
            shifted = {(a+pow(x, j, p)) % p for a in values}
            if not values.isdisjoint(shifted):
                break
            values |= shifted
        else:
            raise AssertionError("Missing collision")
    return len(roots)


def controls(t, s):
    r = s + (t-1).bit_length() - 1
    D, R = 1 << s, 1 << r
    labels = []
    for n in range(2, 1 << t):
        if n % R in (1, R-1):
            if all(q % D not in (1, D-1) for q in range(2, n) if n % q == 0):
                labels.append(n)
    modulus = prod(labels)
    polynomial = X
    for _ in range(r-2):
        polynomial = polynomial**2 - 2
    start = process_time()
    value = 1
    for count, f in enumerate(representatives(t), 1):
        norm = folded(f, r, modulus)
        if not count % 79 or t <= 7:
            assert norm == int(polynomial.resultant(f)) % modulus
        value = value*norm % modulus
    assert count == (3**(t-1) + 3**((t-1)//2))//2
    first = process_time()
    alternate = linear(r, t, modulus)
    end = process_time()
    totals = Counter()
    roots = 0
    for n in labels:
        prime = bool(fmpz(n).is_prime())
        totals[n % R == 1, prime] += 1
        expected = n if prime else 1
        assert gcd(value, n) == gcd(alternate, n) == expected
        if prime:
            roots += direct_collisions(n, t, r)
    print("t, s, r, forms, traces, times (ms)", t, s, r, count, roots,
          round(1000*(first-start), 3), round(1000*(end-first), 3))
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    parameters()
    totals = Counter()
    for t, s in ((7, 3), (8, 3), (9, 3), (9, 4), (10, 3), (10, 4)):
        totals.update(controls(t, s))
    assert totals == {(False, False): 16, (False, True): 16,
                      (True, False): 17, (True, True): 16}
    print("Plus sign, prime, count", sorted(totals.items()))
    # 127 is −1 modulo 64. Its square fails the proper-divisor guard.
    n = 127**2
    assert n < 1 << 14 and n % 64 == 1 and 127 % 8 == 7
    assert gcd(n, linear(6, 14, n)) == n and not fmpz(n).is_prime()
    print("Unguarded linear false pass", n)
