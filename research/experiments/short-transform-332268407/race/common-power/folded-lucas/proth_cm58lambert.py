"""A periodic logarithmic derivative and divisor-table collisions."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_cm58 import principal_depth
from proth_cm58theta import coordinate, weight
from proth_diffusion_fareywhole import divisors, lift
from proth_diffusion_fareypool import FIRST, SIZE


def histogram(index, powers, period):
    return Counter((d % period, (index//d) % period) for d in divisors(powers))


def logarithmic_checks():
    labels = nonzero = 0
    for u in range(1, 8):
        for s in range(1, 64, 2):
            if s % 3 == 0:
                continue
            S = s << u
            n = 1+58*S*S
            points = 0
            for j in range(1, S//2+1):
                square = n-232*j*j
                x = isqrt(square)
                if x*x == square:
                    points += coordinate(x) % 4 != 0
            powers = [(int(p), e) for p, e in fmpz(n).factor()]
            ds = list(divisors(powers))
            assert n % 5 and 2*points == sum(d % 8 != 1 for d in ds)
            for k in range(1, 4):
                modulus = 5**k
                derivative = sum(d*pow(d, -1, modulus) for d in ds if d % 8 != 1)
                assert (derivative-2*points) % modulus == 0
            labels += 1
            nonzero += points > 0
    print("Direct first-layer checks and nonzero counts", labels, nonzero)


def witness(i, factor, period):
    """At u=9 the witnesses are prime or products of two distinct primes."""
    assert 0 <= i < SIZE
    s = FIRST+6*i
    S = s << 9
    index = (S//2)**2
    n = 1+232*index
    s_powers = [(int(p), e) for p, e in fmpz(s).factor()]
    index_powers = [(2, 16)]+[(p, 2*e) for p, e in s_powers]
    primes = (n,) if factor == 1 else (factor, n//factor)
    assert n % factor == 0 and len(set(primes)) == len(primes)
    assert all(p > 2**24 and fmpz(p).is_prime() for p in primes)
    value = 0
    if factor > 1:
        x, y = lift(S, min(primes))
        assert x*x+58*y*y == n and x != 1
        value = weight(coordinate(x)) % 125
        level = max(0, min(principal_depth(p, S) for p in primes))
        assert value == 5**level % 125
    return (value, histogram(index, index_powers, period),
            histogram(n, [(p, 1) for p in primes], period))


def comparisons():
    large = 2**13*3*29*125
    joint = 8*3*29*125
    # Index of passing label, small factor or one, failing label, small factor.
    cases = (
        ("square", large, 47009433, 1, 61857433, 28268819, 1),
        ("square", large, 47038178, 1, 61886178, 21865937, 5),
        ("square", large, 47473918, 1, 62321918, 114132329, 25),
        ("norm", large, 41904375, 27088993, 56856434, 22801313, 5),
        ("norm", large, 78937, 31808297, 2669562, 21451033, 25),
        ("both", joint, 58223191, 17934361, 29469691, 18994793, 5),
        ("both", joint, 40195846, 22702417, 1959346, 18874417, 25),
    )
    for mode, period, i, p, j, q, expected in cases:
        left, square, norm = witness(i, p, period)
        right, square2, norm2 = witness(j, q, period)
        if mode in ("square", "both"):
            s, t = FIRST+6*i, FIRST+6*j
            assert fmpz(s).is_prime() and fmpz(t).is_prime()
            assert (s-t) % period == 0 and square == square2
            if mode == "square":
                assert (s*s << 16).bit_length() == (t*t << 16).bit_length()
                assert (1+58*(s << 9)**2).bit_length() == (1+58*(t << 9)**2).bit_length()
        if mode in ("norm", "both"):
            assert norm == norm2
        assert left == 0 and right == expected
        print(mode, period, i, j, left, right)


def period_checks():
    for k in range(1, 7):
        length = 4*5**(k-1)
        assert pow(3, length, 5**k) == 1
        assert (10**k) % (2**k*5**k) == 0
    assert gcd(59, 232) == 1 and fmpz(-58).jacobi(59) == 1


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    logarithmic_checks()
    comparisons()
    period_checks()
    print("Internal CPU", process_time()-start)
