"""Check octic symbols, shortened endpoints and two pooled quartic cubes."""

from collections import Counter
from math import gcd, prod

import gmpy2 as g
from flint import ctx, fmpz

from grid_inspector_union import ARCHIVE, VARIABLE, P, fixed


def target():
    assert fixed(16) == fixed(3) == 1
    assert all(r % 32 == 1 and r % 3 == 2 for r in VARIABLE)
    assert all(s >= 5 for s in ARCHIVE)
    assert all(s == P or s < P for s in ARCHIVE) and ARCHIVE.count(P) == 1
    other = prod((g.mpz(1) << s) - 1 for s in ARCHIVE if s != P)
    d_max = 4096 * (other * prod(VARIABLE)) ** 4
    assert d_max.bit_length() == 2077188
    assert d_max + 1 < g.mpz(1) << (2 * (P - 1))
    # U = (2^P - 1) * other * prod(VARIABLE). Bound both endpoints.
    bits = 4 * P + d_max.bit_length()
    for bound in (d_max, d_max * (1 - g.mpq(1, 2**256)) ** 4):
        assert (
            2 ** g.mpz(d_max.bit_length() - 1) < bound < 2 ** g.mpz(d_max.bit_length())
        )
    print(
        "Pooled binary squares for sign, inverse three, two",
        bits - 2,
        bits - 4,
        bits - 8,
    )


def symbol(q, f, a):
    """Return the index in the explicit table of eight roots."""
    residue = pow(a, (q - 1) // 8, q)
    return [pow(f, j, q) for j in range(8)].index(residue)


def vector(primes, f, bases):
    assert all(
        q % 8 == 1 and fmpz(q).is_prime() and (1 + f**4) % q == 0 for q in primes
    )
    return tuple(sum(symbol(q, f, a) for q in primes) % 8 for a in bases)


def coarse(f):
    return (1 - f, 1 + f - f**3, f - f**3, 2, 3)


def reference():
    for f in (8, 5896, 2312):
        primes = (17, 241) if f == 8 else (1 + f**4,)
        values = vector(primes, f, coarse(f))
        assert values == (2, 4, 0, 0, 3 if f % 3 == 1 else 7)
        print("Reference", f, primes, values)


def endpoint(f, p, u, base):
    """Return the endpoint decision, and whether the earlier state certifies it."""
    n = 1 + f**4
    factor = 512 if base == 3 else 32
    seed = (n + 1) // 3 if base == 3 else 2
    x = pow(seed, factor * (u // p) ** 4 * p, n)
    y = pow(x, p**3, n)
    assert y == pow(seed, factor * u**4, n)
    if base == 3:
        sign = 1 if f % 3 == 2 else -1
        accepted = y == sign * f % n
        assert accepted == ((f * pow(3, 512 * u**4, n) - sign) % n == 0)
    else:
        accepted = y in {pow(f, j, n) for j in range(8)}
    return accepted, accepted and x * y % n != 1


def checks():
    counts = Counter()
    for second in (31, 8191):
        p = 127
        for t in range(1, 4001):
            r = 1 + 32 * t
            if not fmpz(r).is_prime():
                continue
            u = second * p * r
            f, n = 8 * u, 1 + (8 * u) ** 4
            if fmpz(n).is_prime():
                primes = (n,)
            elif n % 17 == 0 and fmpz(n // 17).is_prime():
                primes = (17, n // 17)
            else:
                continue
            expected = (2, 4, 0, 0, 3 if f % 3 == 1 else 7, 0, 0, 0)
            assert vector(primes, f, coarse(f) + (p, second, r)) == expected
            prime = len(primes) == 1
            counts["prime" if prime else "composite"] += 1
            for base in (2, 3):
                accepted, certified = endpoint(f, p, u, base)
                counts[f"base {base}, prime {prime}, pass {accepted}"] += 1
                if prime:
                    assert accepted
                    assert certified == (pow(base, (n - 1) // p**3, n) != 1)
            if prime:
                counts["three full order"] += all(
                    pow(3, (n - 1) // q, n) != 1 for q in (2, p, second, r)
                )
    print("Small controls", counts)


def cubes():
    counts = Counter()
    for s, factors in ((107, (6113, 7937, 257)), (127, (2753, 353, 449))):
        p = (1 << s) - 1
        b = 31 * p
        assert fmpz(p).is_prime()
        assert all(r % 32 == 1 and r % 3 == 2 and fmpz(r).is_prime() for r in factors)
        u = b * prod(factors)
        assert 4096 * (u // p) ** 4 + 1 < p**2
        for mask in range(8):
            f = 8 * b * prod(r for i, r in enumerate(factors) if mask >> i & 1)
            assert gcd(f, 3) == 1 and f % 128 == 8
            assert (1 if f % 3 == 2 else -1) == (-1) ** mask.bit_count()
            n = 1 + f**4
            prime = bool(fmpz(n).is_prime())
            counts["prime" if prime else "composite"] += 1
            for base in (2, 3):
                accepted, certified = endpoint(f, p, u, base)
                assert not prime or accepted
                assert certified == (prime and pow(base, (n - 1) // p**3, n) != 1)
                counts[f"base {base}, certified"] += certified
                counts[f"base {base}, composite endpoint passes"] += (
                    accepted and not prime
                )
    print("Pooled labels", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.threads = 1
    target()
    reference()
    checks()
    cubes()
