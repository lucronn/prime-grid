"""Exact rational Fourier bounds for products of 1 + 2^(a/b)."""

from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt


def odd_prime_divisors(n):
    for q in range(3, isqrt(n)+1, 2):
        if n % q == 0:
            yield q
            while n % q == 0:
                n //= q
    if n > 1:
        yield n


@lru_cache(None)
def half_order(q):
    """Return half the order of 2 if it is even, or 0 otherwise."""
    x = 2
    for j in range(1, q):
        if x == q-1:
            return j
        if x == 1:
            return 0
        x = 2*x % q
    raise AssertionError("Expected a return to one")


def labels(b):
    """Each label L contributes all L/d for odd d dividing L."""
    result = {1 if b % 3 == 0 else 3}
    for q in odd_prime_divisors(b):
        a = half_order(q)
        if a:
            while gcd(a, b) != 1:
                a //= gcd(a, b)
            result.add(a)
    return sorted(result)


def numerators(values):
    return sorted({a//d for a in values for d in range(1, a+1, 2) if a % d == 0})


def coarse_square(b, values):
    c = Fraction(max(values), b)
    bracket = 1 + (1+2*c)/(1-c)
    return Fraction(3, 2*b)*((2**len(values)-1)*bracket)**2


def sqrt_upper(value):
    """Upward rounding with integer arithmetic, at most 2^-20 excess."""
    scale = 1 << 20
    return Fraction(isqrt(value.numerator*scale**2 // value.denominator)+1, scale)


def terms(m, values):
    """One gcd per nonempty subset of the labels with v2(L) <= v2(m)."""
    parts = []
    for label in values:
        power = label & -label
        if m % power == 0:
            parts.extend([gcd(a, label) for a in parts])
            parts.append(gcd(m, label))
    return parts


def contraction(b, values, k, limit=15):
    def estimate(m):
        return sum(sqrt_upper(Fraction(k*a)) for a in terms(m, values))/m

    upper = sqrt_upper(coarse_square(b, values))/2**limit
    minus_weight = 1 + Fraction(2*k, b)
    for j in range(1, limit+1):
        upper += (minus_weight*estimate(j*b-k) + estimate(j*b+k))/2**j
    return upper


def binary_check(b, values):
    """Reduce a second basis of projected 2-adic logarithms modulo two."""
    chains = {}
    for a in numerators(values):
        odd = a // (a & -a)
        chains.setdefault(odd, []).append(a)
    basis = {}

    def insert(word):
        while word:
            pivot = word.bit_length()-1
            if pivot not in basis:
                basis[pivot] = word
                return
            word ^= basis[pivot]
        raise AssertionError(f"Dependent binary projections at denominator {b}")

    for chain in chains.values():
        scaled = chain[0]
        while scaled < b:
            scaled *= 2
        r = scaled-b
        word = (1 << r) ^ (1 << (scaled//2))
        if 2*r < b:
            word ^= 1 << (2*r)
        insert(word)
        for a in chain[1:]:
            word = 0
            for step in (a//2, a):
                for i in range(step, b, 2*step):
                    if gcd(i, b) == 1:
                        word ^= 1 << i
            insert(word)


def main():
    assert numerators(labels(3)) == [1]
    assert numerators(labels(5)) == [1, 2, 3]
    odd_only = coarse = detailed = 0
    worst = (Fraction(0), 0, 0)
    for b in range(7, 10_000, 2):
        values = labels(b)
        binary_check(b, values)
        if all(a % 2 for a in values):
            odd_only += 1
            continue
        if coarse_square(b, values) < 1:
            coarse += 1
            continue
        detailed += 1
        for k in numerators(values):
            assert 2*k < b and gcd(k, b) == 1
            bound = contraction(b, values, k)
            assert bound < 1
            worst = max(worst, (bound, b, k))
    print("Odd numerators only, coarse bound, refined bound", odd_only, coarse, detailed)
    print("Full binary rank for odd denominators", odd_only+coarse+detailed)
    print("Largest refined upper bound, b, k", *worst)
    assert worst[0] < Fraction(758, 1000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
