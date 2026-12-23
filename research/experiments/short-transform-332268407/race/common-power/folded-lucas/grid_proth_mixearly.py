"""A projective sign and one shared square-series product for both mixed signs."""
from collections import Counter
from itertools import islice
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_circle_sections import thresholds
from grid_proth_mix import bands, independent, labels


def lines(n):
    """Represent primitive pairs up to multiplication by a unit, without factoring n."""
    for g in range(1, n + 1):
        if n % g:
            continue
        m = n // g
        common = gcd(g, m)
        for x in range(m):
            if gcd(x, common) != 1:
                continue
            a = x
            while gcd(a, g) != 1:
                a += m
            yield (g, x), (a, g)


def canonical(n, x, y):
    g = gcd(n, y)
    m = n // g
    return g, x * pow(y // g, -1, m) % m


def lengths(permutation):
    assert set(permutation) == set(permutation.values())
    while permutation:
        start = next(iter(permutation))
        point = start
        period = 0
        while point in permutation:
            point = permutation.pop(point)
            period += 1
        assert point == start
        yield period


def projective_checks():
    totals = Counter()
    for m, count in ((3, 2), (5, 7), (7, 12), (9, 4)):
        for sign in (1, -1):
            for j in range(count):
                d = 2 + 3*j if sign == 1 else 4 + 12*j
                n = (d << m) + sign
                if n >= ((1 << m) - 1)**2:
                    continue
                points = dict(lines(n))
                seed = {key: canonical(n, x - 2*y, x + y)
                        for key, (x, y) in points.items()}
                reflection = {key: canonical(n, -3*y, x)
                              for key, (x, y) in points.items()}
                parity = sum(period % 2 == 0 for period in lengths(seed)) % 2
                cycles = Counter(lengths(reflection))
                assert set(cycles) <= {1, 2}
                assert cycles[1] == sum((x*x + 3) % n == 0 for x in range(n))
                assert parity == cycles[2] % 2 == int(fmpz(n).is_prime())
                totals["labels"] += 1
                totals["points"] += len(points)
                totals["primes"] += parity
    print("Projective checks", dict(totals))
    assert totals == {"labels": 44, "points": 196_102, "primes": 19}


def mixed_product(positive, negative):
    """Compute the complete Laurent product only at reduced sizes."""
    top = max(positive, negative)
    modulus = 2_147_483_647
    assert 14 * isqrt(top) < modulus
    first = nmod_poly([], modulus)
    second = nmod_poly([], modulus)
    for x in range(1, isqrt(2 * top) + 1):
        first[x*x] = 1
    for cap, step, forms in ((positive, 1, ((16, 2), (8, 3), (-8, 2))),
                             (negative, 2, ((3, 2), (6, 3), (-2, 2)))):
        for multiplier, weight in forms:
            for y in range(1, isqrt(cap // abs(multiplier)) + 1, step):
                exponent = top + multiplier * y*y
                second[exponent] += weight
    return first * second, top


def interval_count(n, cap):
    for index, c in enumerate(thresholds()):
        if (c - 1) * n > cap:
            return index - 1


def coefficient_checks():
    positive, negative = bands(3)
    selected = list(labels(9, positive + negative))
    top_plus = max(n for n, _, sign in selected if sign == 1)
    top_minus = max(n for n, _, sign in selected if sign == -1)
    start = process_time()
    product, shift = mixed_product(top_plus, top_minus)
    print("Mixed caps, multiplication CPU seconds", top_plus, top_minus, process_time()-start)
    decisions = {}
    for residue, cap in ((17, top_plus), (7, top_minus)):
        totals = Counter()
        for n in range(residue, cap + 1, 24):
            score = int(product[n + shift])
            k = interval_count(n, cap)
            assert 1 <= k <= 11
            prime = min(30, score) in (5 + 2*k, 7 + 2*k)
            assert prime == bool(fmpz(n).is_prime())
            totals["labels"] += 1
            totals["primes"] += prime
            totals["saturated"] += score >= 30
            decisions[n] = prime
        print("Residue, complete check", residue, dict(totals))
    for n, d, sign in selected:
        assert independent(9, n, d, sign) == decisions[n]
    print("Independent mixed labels, primes", len(selected), sum(decisions[n] for n, _, _ in selected))


def large_parameters():
    # Compare the pair (coefficient of 2^M, constant term) lexicographically.
    # All constant terms in these comparisons have absolute value below 2^32.
    positive, negative = bands(27)
    for rows, sign, first in ((positive, 1, 8), (negative, -1, 2*(2**30 + 1))):
        last = max(start + 12*(count-1) for start, count, _ in rows)
        cap = (last, sign)
        peaks = []
        for d in (first, last):
            count = sum(((c-1)*d, (c-1)*sign) <= cap
                        for c in islice(thresholds(), 1, 14))
            peaks.append(count)
        print("Sign, endpoint multipliers, endpoint k", sign, first, last, peaks)
        assert peaks == ([11, 1] if sign == 1 else [1, 1])
    assert pow(2, 332_192_807, 97)*2 % 97 == 96
    assert pow(2, 332_192_807, 7)*5 % 7 == 6


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    projective_checks()
    coefficient_checks()
    large_parameters()
    print("Total CPU seconds", process_time()-start)
