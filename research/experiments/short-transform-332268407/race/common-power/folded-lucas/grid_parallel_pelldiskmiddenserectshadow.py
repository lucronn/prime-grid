"""Limit on the density of new trial primes skipped by old projected directions."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import gcd as big_gcd
from gmpy2 import mpz

from grid_parallel_pelldiskmiddenserectforecast import order_rule, prime_range
from grid_parallel_pelldiskmiddenserectrate import PRIMES, order


def weight(w):
    return Fraction(1, w * w) * prod(
        Fraction(int(q) ** 3, int(q) ** 3 - 1) for q, _ in fmpz(w).factor()
    )


def small(w, new):
    values = []
    for q in PRIMES:
        if q > new:
            break
        if new % q:
            continue
        while new % q == 0:
            new //= q
        if q % 3 != 1:
            continue
        factors = [int(r) for r, _ in fmpz(q - 1).factor()]
        d = order(4, q, factors)
        e = order(-3, q, factors)
        m = lcm(d, e)
        if m // gcd(m, 6) != w:
            continue
        if m % 2 == 0 and pow(-12, m // 2, q) != 1:
            continue
        if m % 3 == 0:
            if pow(-3, m // 3, q) == 1:
                branch = 1
            elif pow(4, m // 3, q) == 1:
                branch = 2
            else:
                continue
        else:
            branch = 3
        values.append((q, w, branch))
    return values, new


def widths(limit):
    # Keep only prime powers whose first occurrence has index exactly w.
    earlier = [1] * (limit + 1)
    for w in range(1, limit + 1, 2):
        if w % 3 == 0:
            continue
        full = big_gcd((mpz(1) << (12 * w)) - 1, mpz(3) ** (6 * w) - 1)
        assert full % earlier[w] == 0
        new = int(full // earlier[w])
        if new == 1:
            continue
        for j in range(5 * w, limit + 1, 2 * w):
            if j % 3:
                earlier[j] *= new
        yield w, new


def head(limit):
    prior = []
    middle = Fraction()
    for w, new in widths(limit):
        if w == 1:
            assert new == 91
            continue
        if w <= 127:
            valid, remaining = small(w, new)
            prior.extend(valid)
            assert remaining == 1
            continue
        # Each new eligible prime contributes at least a factor 6w+1.
        count = 0
        while new >= 6 * w + 1:
            count += 1
            new //= 6 * w + 1
        middle += Fraction(count, w * w)
    assert len(prior) == 24
    return prior, middle


def direction(p, w):
    # Raising to six removes exactly the 2,3 components permitted here.
    h = 6
    for i in range(w):
        for j in range(w):
            if gcd(gcd(i, j), w) == 1 and pow(4, h * i, p) == pow(-3, -h * j, p):
                return i, j
    raise AssertionError("Missing residue pair")


def chance(rows):
    # Collections using disjoint prime supports are independent.
    groups = []
    for row in rows:
        old = groups
        groups = []
        joined = [row]
        for group in old:
            if any(gcd(r[1], row[1]) > 1 for r in group):
                joined.extend(group)
            else:
                groups.append(group)
        groups.append(joined)
    survives = Fraction(1)
    for group in groups:
        covered = Fraction()
        for size in range(1, len(group) + 1):
            for selected in combinations(group, size):
                if any(
                    (a[3] * b[4] - a[4] * b[3]) % gcd(a[1], b[1])
                    for a, b in combinations(selected, 2)
                ):
                    continue
                covered += (-1) ** (size + 1) * weight(lcm(*(r[1] for r in selected)))
        survives *= 1 - covered
    return 1 - survives


def law(rules, middle, limit):
    x, y, union = [chance([r for r in rules if r[2] & branch]) for branch in (1, 2, 3)]
    all_covered = (4 * (x + y) - union) / 7
    one_branch = (2 * union - x - y) / 7
    assert 0 < x + y - union < min(x, y)
    print(
        "Predicted x, y, union, both", *(float(c) for c in [x, y, union, x + y - union])
    )
    print("Predicted full skip, partial", float(all_covered), float(one_branch))
    log_min = arb(6 * limit + 1).log() / arb(2).log()
    factor = arb(3).zeta() * 7 / 8 * 26 / 27
    scale = arb(1) / arb(limit).sqrt()
    constant = 14 * (1 + scale) ** 2 / log_min
    tail = factor * 4 * constant * scale
    mid = factor * arb(middle.numerator) / middle.denominator
    ceiling = arb(all_covered.numerator) / all_covered.denominator + mid + tail
    print("Bounds", tail, mid, ceiling)
    assert ceiling < arb("0.0807")


def sample(rules):
    start = process_time()
    counts = Counter()
    for p in prime_range(2**26 + 1, 2**26 + 2**22):
        r = order_rule(p)
        if r is None:
            continue
        d, e, mx, my, _ = r
        m = lcm(d, e)
        branch = 3
        if mx % 3 == 0:
            branch = 1
        elif my % 3 == 0:
            branch = 2
        allowed = branch
        for _, w, mask, u, v in rules:
            if (
                mask & allowed
                and m % w == 0
                and pow(4, u * m // w, p) == pow(-3, -v * m // w, p)
            ):
                allowed &= ~mask
        counts[branch, allowed] += 1
    total = sum(counts.values())
    full = sum(counts[branch, 0] for branch in (1, 2, 3))
    partial = counts[3, 1] + counts[3, 2]
    assert (total, full, partial) == (42310, 1512, 505)
    print(
        "Fresh interval, full and partial counts, rates, CPU s",
        total,
        full,
        partial,
        full / total,
        partial / total,
        process_time() - start,
    )


def main():
    ctx.prec = 128
    ctx.threads = 1
    first = process_time()
    limit = 8192
    raw, middle = head(limit)
    rules = [(p, w, b, *direction(p, w)) for p, w, b in raw]
    law(rules, middle, limit)
    sample(rules)
    print("CPU s", process_time() - first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    main()
