"""Bound one-way state compression of the lag-24 weighted root."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import compress
from math import ceil, isqrt, log


X = 1 << 24
B = 1 << 20
ELL = 54_999_925 // 2
LABELS = 126_541_687
SCALE = 1 << 54
EXCEPTION = Fraction(1, 1 << 35)


def log_bounds(value):
    """Rational bounds on log(value) via the atanh series."""
    def series(z):
        partial = sum(2 * z**j / j for j in range(1, 37, 2))
        return partial, partial + 2 * z**37 / (37 * (1 - z*z))

    k = value.bit_length() - 1
    base = 1 << k
    a, b = series(Fraction(1, 3))
    c, d = series(Fraction(value - base, value + base))
    return (Fraction(int((k*a + c) * SCALE), SCALE),
            Fraction(ceil((k*b + d) * SCALE), SCALE))


def sieve_products():
    """Count all factors. Store just the small primes for prefix deletion."""
    odd = bytearray([1]) * (X // 2)
    odd[0] = 0
    for p in range(3, isqrt(X) + 1, 2):
        if odd[p // 2]:
            start = p*p // 2
            odd[start::p] = bytes((len(odd) - start + p - 1) // p)
    width = count = center = 0
    product = SCALE
    head = []
    for r in (1, 7):
        for p in compress(range(r, X, 8), odd[r // 2::4]):
            count += 1
            width += 2 * p.bit_length()
            if p > B:
                center += (SCALE + p - 1) // p
            if p < 16_384:
                head.append(p)
            else:
                product -= (2 * product) // (p + 2)
    assert width < ELL - 256
    head.sort()
    assert all(q >= p + 2 for p, q in zip(head, head[1:]))
    suffix = [product]
    for p in reversed(head):
        product -= (2 * product) // (p + 2)
        suffix.append(product)
    print("split primes, CRT width upper, center charge upper", count, width, center / SCALE)
    return head, suffix[::-1], center, count


def price():
    head, suffix, center, count = sieve_products()
    ln2 = log_bounds(2)
    fixed = log_bounds(45 * LABELS)
    assert LABELS * (3 * Fraction(1, 2**64) + Fraction(1, 2**120)
                     + 28 * Fraction(1, 2**96)) < EXCEPTION

    def budget(bits, upper):
        rounding = 0 if upper else count
        return (bits * ln2[upper] + fixed[upper]
                + Fraction(center - rounding, SCALE) + Fraction(1, 2**128))

    def bound(bits, upper=True):
        d = budget(bits, upper)
        m = int(d)
        f = d - m
        rounding = 0 if upper else count
        return ((1-f) * suffix[m] + f * suffix[m+1] - rounding) / SCALE + EXCEPTION

    cutoff = bisect_right(head, 768)
    for bits in (70, 280):
        simple = Fraction(suffix[cutoff], SCALE) * (1 + 2 * budget(bits, True) / 768)
        print("bits, budget, fixed, greedy", bits, float(budget(bits, True)),
              float(simple + EXCEPTION), float(bound(bits)))
    for target in (Fraction(1, 2), Fraction(50_617_259, 100_000_000)):
        bits = 0
        while bound(bits + 1) < target:
            bits += 1
        assert bound(bits) < target <= bound(bits + 1, False)
        print("target, excluded bits, last upper, next lower",
              float(target), bits, float(bound(bits)), float(bound(bits + 1, False)))


def check_inequality():
    # Three-point laws with a common denominator. Permuting a law stays in the grid.
    laws = [(i, j, 10-i-j) for i in range(11) for j in range(11-i)]
    costs = [sum(k/10 * log(3*k/10) for k in law if k) for law in laws]
    for a, u in enumerate(laws):
        for b, v in enumerate(laws):
            collision = 3 * sum(i*j for i, j in zip(u, v)) / 100
            assert 1 - collision <= costs[a] + costs[b] + 1e-12
    print("law pairs", len(laws)**2)


def divergence(values, modulus):
    counts = Counter(x % modulus for x in values)
    return sum(c * log(c * modulus / len(values)) for c in counts.values()) / len(values)


def check_rectangles(a, b):
    """Enumerate pairs directly and compare to a separate CRT prefix calculation."""
    primes = (3, 5)
    survivors = [0, 0]
    costs = [0.0, 0.0]
    total = 0
    for state in range(2):
        lows = [l for l in range(a) if (l // 3) % 2 == state]
        for index in range(3):
            highs = [h for h in range(b) if (h // 4 + state) % 3 == index]
            size = len(lows) * len(highs)
            total += size
            modulus = 1
            previous = 0
            for j, p in enumerate(primes):
                modulus *= p*p
                current = divergence(lows, modulus) + divergence(highs, modulus)
                costs[j] += size * (current - previous)
                previous = current
            for l in lows:
                for h in highs:
                    value = (l + 2*h + index)**2 - 1
                    for j, p in enumerate(primes):
                        if value % p == 0 and value % (p*p) != 0:
                            break
                        survivors[j] += 1
    assert total == a*b
    previous = total
    for p, alive, cost in zip(primes, survivors, costs):
        assert (p+2)*alive <= p * previous + 2 * cost + 1e-9
        previous = alive
    assert sum(costs) / total <= log(6) + log(1 + 225/a) + log(1 + 225/b)
    print("pairs, survivors, KL costs", total, survivors, [c / total for c in costs])


if __name__ == "__main__":
    check_inequality()
    check_rectangles(173, 259)
    check_rectangles(227, 311)
    price()
