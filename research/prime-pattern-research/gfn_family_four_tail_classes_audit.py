"""Exact finite check for three couplings of random compatible tail cosets."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isqrt, prod


ROWS = (5, 13, 19, 20, 23, 29)
COINS = ((1, 2), (2, 3), (4, 5), (1, 1), (3, 4), (5, 6))
PRIMES = (97, 113, 193)
INDICES = range(len(ROWS))


def cosets(q, rows):
    assert all(q % p for p in range(2, isqrt(q) + 1))
    k, rem = divmod(q - 1, 16)
    assert rem == 0
    root = next(r for r in range(q) if r * r % q == 2)
    target = -pow(4, -2, q) % q
    classes = {}
    for z in range(1, q):
        sign = pow(root * z, (q - 1) // 2, q)
        compatible = sign == pow(-1, k, q)
        value = pow(z, 8, q)
        assert compatible == (pow(value, k, q) == pow(target, k, q))
        if compatible:
            classes[value] = classes.get(value, 0) + 1
    assert len(classes) == k and set(classes.values()) == {8}
    return k, [pow(z, 8, q) if pow(z, 8, q) in classes else None for z in rows]


def combine(left, right):
    """Unnormalized integer mass of the union of two independent strike masks."""
    out = Counter()
    for a, x in left.items():
        for b, y in right.items():
            out[a | b] += x * y
    return out


def probabilities(gates, mode):
    law = Counter({0: 1})
    for i, (num, den) in enumerate(COINS):
        law = combine(law, {0: num, 1 << i: den - num})
    for k, values in gates:
        classes = Counter()
        singletons = []
        for i, value in enumerate(values):
            if value is not None:
                classes[value] |= 1 << i
                singletons.append(1 << i)
        masks = singletons if mode in ("row", "exclusive") else list(classes.values())
        if mode in ("exclusive", "coset"):
            assert len(masks) <= k
            law = combine(law, Counter(masks + [0] * (k - len(masks))))
        else:
            assert mode in ("class", "row")
            for mask in masks:
                law = combine(law, {0: k - 1, mask: 1})
    total = sum(law.values())
    return [Fraction(sum(count for struck, count in law.items() if subset & ~struck), total)
            for subset in range(1 << len(ROWS))]


def audit(gates):
    lower, actual, reference, upper = (
        probabilities(gates, mode) for mode in ("class", "coset", "row", "exclusive"))
    marginal = [Fraction(num, den) * prod(Fraction(k - 1, k) for k, values in gates
                                          if values[i] is not None)
                for i, (num, den) in enumerate(COINS)]
    loss, gain = {}, {}
    for i, j in combinations(INDICES, 2):
        joint = [(k, values[i] == values[j]) for k, values in gates
                 if values[i] is not None and values[j] is not None]
        same = prod(Fraction(k, k - 1) for k, shared in joint if shared)
        separate = prod(1 - Fraction(1, (k - 1) ** 2) for k, _ in joint)
        loss[i, j] = marginal[i] * marginal[j] * (same - 1)
        gain[i, j] = marginal[i] * marginal[j] * (1 - separate)
    for subset, observed in enumerate(actual):
        selected = [i for i in INDICES if subset & (1 << i)]
        expected = 1 - prod(1 - marginal[i] for i in selected)
        assert reference[subset] == expected
        pairs = list(combinations(selected, 2))
        floor = expected - sum(loss[pair] for pair in pairs)
        ceiling = expected + sum(gain[pair] for pair in pairs)
        assert floor <= lower[subset] <= observed <= upper[subset] <= ceiling
        if len(selected) == 2:
            assert floor == lower[subset] and upper[subset] == ceiling
    return Counter((a > r) - (a < r) for a, r in zip(actual, reference))


def tail():
    # Compare (1 + k*2^24)^16 to 2^1351 without logarithmic rounding.
    lo, hi = 1 << 60, 1 << 61
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (1 + (mid << 24)) ** 16 > 1 << 1351:
            hi = mid
        else:
            lo = mid
    assert (1 + (lo << 24)) ** 16 <= 1 << 1351 < (1 + (hi << 24)) ** 16
    crude = (40 << 23) * 16 // 1351
    factors = [((40 << j) + 1) * 16 // 1351 for j in range(23)]
    count = sum(factors)
    assert count < crude and factors[:2] == [0, 0]
    print("K, crude count, split count", hi, crude, count)
    for rate, limit in ((Fraction(3, 4), 1), (Fraction(2), 6)):
        loss = rate**2 / 2 * Fraction(count, hi - count)
        gain = rate**2 / (2 * (hi - 2))
        assert loss < Fraction(limit, 10**12)
        print("lambda, loss, gain", rate, float(loss), float(gain))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable integer and rational assertions")
    k, values = cosets(2753, (29, 35))
    assert k > 169 and values[0] is not None and values[0] == values[1]
    print("Collision q, k, class", 2753, k, values[0])
    table = [cosets(q, ROWS) for q in PRIMES]
    effects = Counter()
    for n in range(len(table) + 1):
        for gates in combinations(table, n):
            effects.update(audit(gates))
    assert min(effects.values()) > 0 and set(effects) == {-1, 0, 1}
    print("Exact sublists by sign of change", dict(effects))
    tail()
