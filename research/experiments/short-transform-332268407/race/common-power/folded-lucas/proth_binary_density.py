"""Shared-residue model for the binary phase family. No large powers are evaluated."""
from fractions import Fraction
from itertools import combinations
from math import comb, expm1, gcd, isqrt, lcm, log, log1p, pi, prod

import numpy as np

N = 10_000_000
D = 32_045
M = 6_000_000
ALL = 8_994_752
ERROR = Fraction(8186, 1_000_000)


def coverage(count, rate, terms):
    """Even Bonferroni truncation with exact rational moment bounds."""
    assert terms in (4, 8) and 5*(N - 2*terms) >= 4*N
    lower = Fraction(0)
    for size in range(1, terms + 1):
        pairs = comb(size, 2)
        if size % 2:
            ratio = 1 - Fraction(5*pairs, N)
        else:
            ratio = -Fraction(N, N - 2)**(2*pairs)
        lower += comb(count, size)*rate**size*ratio
    clean = lower - ERROR*Fraction(count, M)
    independent = -expm1(count*log1p(-float(rate)))
    print("rate, labels, terms, independent, lower, clean lower",
          float(rate), count, terms, independent, float(lower), float(clean))
    return clean


def rates():
    """Floating estimates for model calibration, separate from the rational bounds."""
    flags = np.ones(N + 1, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(N) + 1):
        if flags[p]:
            flags[p*p::p] = False
    primes = np.flatnonzero(flags)
    assert len(primes) == 664_579
    wheel = np.prod(1 - 1/primes)
    chi = np.where(primes % 4 == 1, 1, np.where(primes % 4 == 3, -1, 0))
    partial = np.prod(1 - chi/primes)
    ratio = 4/(pi*partial)
    rate = 1/(wheel*332_192_882*log(2))
    print("wheel, character product, split multiplier, rate, adjusted",
          wheel, partial, ratio, rate, rate*ratio)


def slopes(divisor, limit):
    bound = divisor*limit
    primitive, reduced, canonical = [], set(), set()
    for u in range(1, isqrt(bound) + 1, 2):
        for s in range(1, isqrt(bound)//2 + 1, 2):
            norm = u*u + 4*s*s
            if norm > bound:
                continue
            common = gcd(u, s)
            multiplier = divisor//gcd(norm, divisor)
            if common == 1 and multiplier**2*norm <= bound:
                canonical.add((u, s))
            if norm % divisor == 0:
                reduced.add((u//common, s//common))
                if common == 1:
                    primitive.append((u, s))
    assert canonical == reduced
    print("divisor, limit, primitive, distinct including scaled pairs",
          divisor, limit, len(primitive), len(reduced))
    return primitive, reduced


def control():
    divisor, limit, m = 17, 41, 300
    labels, _ = slopes(divisor, limit)
    assert len(labels) == 8
    old, new = slopes(17, 101)
    assert (1, 1) in new and (1, 1) not in old
    bad = {}
    for q in (43, 53, 61):
        masks = []
        for u, s in labels:
            roots = {t for t in range(q) if ((u*t)**2 + 4*s*s) % q == 0}
            assert len(roots) == (2 if q % 4 == 1 else 0)
            masks.append(roots)
        bad[q] = masks
        if q % 4 == 1:
            for i, j in combinations(range(len(labels)), 2):
                u, s = labels[i]
                v, t = labels[j]
                assert (masks[i] == masks[j]) == (((s*v)**2 - (t*u)**2) % q == 0)
                assert not masks[i] & masks[j] or masks[i] == masks[j]
        print(q, "distinct bad sets", len(set(map(frozenset, masks))))

    modulus = divisor*lcm(*range(1, limit + 1, 2))**2
    first = -pow(2, 2 - m, modulus) % modulus
    if first % 2 == 0:
        first += modulus
    histogram = [0]*(1 << len(labels))
    for j in range(53*61):
        x = first + 2*modulus*j
        w = 1 + (x << (m - 2))
        common = 2*w - 1
        mask = 0
        for i, (u, s) in enumerate(labels):
            norm = u*u + 4*s*s
            n = 1 + ((u*u*x*(w//norm)) << m)
            assert n*norm == (common*u)**2 + 4*s*s
            assert all(n % k == 1 for k in range(3, limit + 1, 2))
            if n % 53 and n % 61:
                mask |= 1 << i
        histogram[mask] += 1
    checked = 0
    for size in range(1, 5):
        for ids in combinations(range(len(labels)), size):
            target = sum(1 << i for i in ids)
            actual = sum(freq for mask, freq in enumerate(histogram) if mask & target == target)
            predicted = prod(q - len(set.union(*(bad[q][i] for i in ids))) for q in (53, 61))
            assert actual == predicted
            checked += 1
    assert checked == 162
    print("CRT representatives, subset counts checked", sum(histogram), checked)


def main():
    assert D*N < N*N
    entropy = 41_096_440 - (1 + D.bit_length() + 4*N)
    assert (N + 80_000).bit_length() == 24 and entropy - 24*40_000 == 136_424
    control()
    rates()
    for count in (M, ALL):
        for rate in (Fraction(12, 10**8), Fraction(1246, 10**10)):
            for terms in (4, 8):
                assert coverage(count, rate, terms) > Fraction(1, 2)
    assert coverage(ALL, Fraction(8, 10**8), 8) > Fraction(1, 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
