"""Small controls for the lower bound on gates producing a universal multiple."""

from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, isqrt, prod


def constants():
    # Bennett et al., Theorem 1.2 with q=8, ln(2) between 2/3 and 7/10.
    b = 35
    x = 1 << b
    assert x >= 8_000_000_000 and b*2 > 3*20
    main = 4*(Fraction(1, 4)-Fraction(1, 160*20))
    band = main/Fraction(7, 10)-Fraction(1, 8)
    assert band > Fraction(13, 10)
    assert (main/4)/Fraction(7, 10) > Fraction(1, 8)
    assert 13*x > 10*(x+3)
    assert Fraction(13, 10)*x-1 > Fraction(647, 1000)*2*x
    assert 6**1000 < 2**(4*647)
    assert 3**3 < 2**5 and Fraction(3, 4)*Fraction(5, 6) < Fraction(647, 1000)

    # Each optimum is bounded by its two neighbouring ratios.
    correction = Fraction(1)
    for p, e in zip((2, 3, 5, 7, 11, 13), (5, 3, 2, 1, 1, 1), strict=True):
        assert (e+1)**4 >= p*e**4 and (e+2)**4 <= p*(e+1)**4
        correction *= Fraction((e+1)**4, p**e)
    assert correction < 9**4
    assert (324*b*b)**2 < (b-4)**2*x
    assert (b+1)**4 < 2*b**4
    print("First valid depth, prime mass ratio above", b, float(band))


def first_witnesses():
    """Three primes in the scheduled 48-bit band, checked by trial division."""
    factors = (8_796_093_023_213, 8_796_093_023_513)
    safe = tuple(2*q+1 for q in factors)
    witness = 17_592_186_044_437
    for n in (*factors, *safe, witness):
        assert n % 2 and all(n % d for d in range(3, isqrt(n)+1, 2))
    assert all(2**44 < p < 2**48 for p in (*safe, witness))
    assert prod(factors) > 4*2**48 and gcd(*factors) == 1
    for p in safe:
        for base in (2, 3):
            assert pow(base, 2, p) != 1
    assert witness % 8 == 5
    assert all(pow(a, (witness-1)//2, witness) == witness-1 for a in (2, -2))
    print("Order witnesses and nonsquare witness", *safe, witness)


@cache
def big_primes(n):
    """Distinct prime divisors above 16 for the short circuit controls."""
    divisors = set()
    for d in range(2, isqrt(n)+1):
        if n % d == 0:
            if d > 16:
                divisors.add(d)
            while n % d == 0:
                n //= d
    if n > 16:
        divisors.add(n)
    return divisors


def prefixes():
    """Enumerate attainable sets of absolute register values, retaining old registers."""
    states = {frozenset((0, 1))}
    for t in range(1, 6):
        following = set()
        for values in states:
            for a, b in combinations_with_replacement(sorted(values), 2):
                for value in (a+b, b-a, a*b):
                    following.add(values | {value})
        states = following
        scale = 1 << (t-1)
        threes = {0, 1, 2} | {3**(1 << j) for j in range(t-1)}
        for values in states:
            maximum = max(values)
            radical = prod(set().union(*(big_primes(n) for n in values)))
            assert maximum <= 2**scale
            assert maximum*radical <= (4 if radical > 1 else 1)*2**scale
            if t >= 2:
                assert radical <= 2**(scale//2+3)
            if maximum**1000 >= 2**(647*scale):
                assert values == threes or all(n & (n-1) == 0 for n in values)
        print("Gates and reachable register sets", t, len(states))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    constants()
    prefixes()
    first_witnesses()
