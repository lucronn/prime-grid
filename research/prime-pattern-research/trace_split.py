"""Small exact controls for the variable-index norm reduction in trace_norm.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod

from character import jacobi
from cubic_period_sparse import floor_root
from overlap_check import factor
from structure import primes_through
from trace_norm import binary


def pell_factor(n):
    """Return the least prime factor if all p²−1 have the same square class."""
    best = n
    for k in range(1, n.bit_length()):
        for h in range(1, k+1):
            ceiling = 1+floor_root((n << h)-1, k)
            if ceiling % 2 == 0:
                divisor = gcd(ceiling//2, n)
                if 1 < divisor < best:
                    best = divisor
    return best


def chain(n):
    value = pell_factor(n)
    result = []
    while value <= n:
        count = 0
        while n % value == 0:
            count += 1
            n //= value
        if count:
            result.append((value, count))
        value = 2*value*value-1
    assert n == 1
    return result


def shared_class(p, r):
    radicand = (p*p-1)*(r*r-1)
    return isqrt(radicand)**2 == radicand


def literal(n, q, factors):
    masked = 1
    for x in range(n):
        if gcd(x*x-4, n) == 1:
            masked = masked*binary(x, q, n) % n
    for p, e in factors:
        predicted = (-1)**(q//2)*jacobi(p*p-1, q)
        assert (masked-predicted) % p**e == 0
    assert 1 < gcd(masked-1, n) < n


def controls():
    primes = primes_through(257)
    indices = primes[2:]
    stats = Counter()
    firsts = Counter()
    worst = Fraction(1)
    wider_worst = Fraction(1)
    for n in range(5, 4096, 2):
        if n % 3 == 0:
            continue
        factors = factor(n, primes)
        if factors == [(n, 1)]:
            continue
        stats["composites"] += 1
        stats["repeated"] += any(e > 1 for _, e in factors)
        shared = True
        first = None
        bits = 2*n.bit_length()+5
        for (p, _), (r, _) in combinations(factors, 2):
            stats["pairs"] += 1
            if shared_class(p, r):
                stats["common pairs"] += 1
                continue
            shared = False
            # Exact mass per integer in the bin, scaled by bits * 2^(bits-1).
            weights = 0
            split = None
            for q in indices:
                sign = jacobi((p*p-1)*(r*r-1), q)
                if n % q == 0 or sign == -1:
                    weights += 1 << (bits-q.bit_length())
                if sign == -1 and n % q and split is None:
                    split = q
            mass = Fraction(weights, bits << (bits-1))
            worst = min(worst, mass)
            stats["truncated mass below theorem"] += mass < Fraction(1, 2*bits*(bits+1))
            wider_bits = 3*n.bit_length()+15
            wider_mass = mass*bits/wider_bits
            wider_worst = min(wider_worst, wider_mass)
            stats["wider truncated mass below theorem"] += wider_mass < Fraction(1, 4*wider_bits)
            if split is None:
                stats["no opposite signs"] += 1
            else:
                firsts[split] += 1
                first = min(first or split, split)
        if shared:
            assert chain(n) == factors
            stats["Pell cases"] += 1
        if first and n <= 511:
            literal(n, first, factors)
            stats["literal splits"] += 1
    print("census", dict(stats), "first opposite signs", dict(sorted(firsts.items())))
    print("minimum truncated mass including trial factors", worst, float(worst))
    print("wider sampler through 257", wider_worst, float(wider_worst))


def stress():
    primes = primes_through(97)
    cases = set()
    for p, r in combinations(primes, 2):
        if shared_class(p, r):
            cases.add(((p, 1), (r, 1)))
    print("shared prime pairs through 97", sorted(cases))
    for seed in (5, 7):
        value = seed
        for level in range(1, 4):
            value = 2*value*value-1
            if factor(value, primes_through(isqrt(value))) != [(value, 1)]:
                continue
            assert shared_class(seed, value)
            for a, b in ((1, 1), (4, 2), (2, 3)):
                cases.add(((seed, a), (value, b)))
    for factors in sorted(cases):
        n = prod(p**e for p, e in factors)
        assert chain(n) == list(factors)
    print("including powers and skips", len(cases), "largest prime", max(row[-1][0] for row in cases))


if __name__ == "__main__":
    controls()
    stress()
