"""Replay the 28 schedules printed by output_shared --witnesses.

Use Cramer's rule on an independent minor of the tail forms and the
full integer cofactors. Include explicit signed shifts in the input
bounds. These costs apply only to the schedules supplied on stdin.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd
from sys import stdin

from gfn_family_four_sign_pell24_output_global_edges import (
    COFACTORS, GEOMETRIES, HALF, INDICES, INPUTS, M, Q, SLOTS, T_LIMIT,
    carry_radius, center, coordinates, dot, fits, projection, taps,
)
from gfn_family_four_sign_pell24_output_global_price import minimum_atoms
from gfn_family_four_sign_pell24_output_neighbors import cost, plan


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i*x*determinant([r[:i]+r[i+1:] for r in rows[1:]])
               for i, x in enumerate(rows[0]) if x)


def solve(words, target, p):
    for indices in combinations(range(5), len(words)):
        rows = [tuple(word[i] for word in words) for i in indices]
        det = determinant(rows)
        if det % p:
            break
    else:
        raise ValueError("Dependent group inputs")
    weights = []
    for k in range(len(words)):
        replaced = [row[:k]+(target[i],)+row[k+1:] for row, i in zip(rows, indices, strict=True)]
        weights.append(center(determinant(replaced)*pow(det, -1, p), p))
    assert all(weights)
    for column, expected in zip(zip(*words, strict=True), target, strict=True):
        assert (dot(column, weights)-expected) % p == 0
    return weights


def check(line):
    values = iter(map(int, line.split()))
    scales = tuple(next(values) for _ in SLOTS)
    assert min(scales) > 0 and sum(scales) <= T_LIMIT and cost(plan(scales)) > 23
    pivots, groups = set(), set()
    worst = Fraction()
    products = 0
    records = []
    for p in INPUTS:
        pivot, lead, n = next(values), next(values), next(values)
        assert pivot in SLOTS and 0 <= lead <= 10 and 2 <= n <= 5
        pivots.add(pivot)
        products += 1+n
        slots = [i for i in SLOTS if i != pivot]
        head = COFACTORS[pivot]
        head_limit = Q[pivot]+dot(scales, INDICES)
        target = list(coordinates(scales, pivot).values())
        if lead:
            k = (lead-1)//2
            target[k] -= head if lead % 2 else -head
            head_limit += HALF[slots[k]]
        words = [tuple(next(values) for _ in slots) for _ in range(n)]
        radii = [head_limit]
        for word in words:
            assert gcd(*word) == 1 and word > (0,)*5
            assert sum(map(abs, word)) <= 3
            radii.append(sum(abs(x)*HALF[i] for i, x in zip(slots, word, strict=True)))
            if sum(map(abs, word)) > 1:
                groups.add(word[:pivot]+(0,)+word[pivot:])
        assert all(fits(r, 32) for r in radii)
        weights = [head, *solve(words, target, p)]
        records.append((p//(2*M), pivot, lead, words, weights[1:]))
        for _, a, b, j in GEOMETRIES:
            scale, x, y, u, v, extra = taps(a, b, j, p)
            for factor in (1, 3):
                bounded = [abs(center(factor*scale*w, p)) for w in weights]
                delay = abs(u)+2*abs(v)+abs(extra)
                carry = (abs(x)+2*abs(y)+delay)*carry_radius(scales, a, b, factor)
                total = dot(radii, bounded)+carry+(p << 31)
                worst = max(worst, Fraction(total, p << 32))
    assert products == 23 and next(values, None) is None
    # Only groups formed before recovering the level can help form it.
    # With many groups, two atoms suffice for a conservative lower bound.
    atoms = minimum_atoms(scales, sorted(groups)) if len(groups) <= 8 else 2
    # Grant free shifts of a head into the requested leading form.
    narrow = len(groups)+atoms+len(pivots)+2
    valid = set(pivots)
    for _, a, b, _ in GEOMETRIES:
        for h in tuple(valid):
            for factor in (1, 3):
                _, word, low, high = projection(scales, h, a, b, factor)
                if not (fits(word, 32) and fits(low, 64) and fits(high, 64)):
                    valid.discard(h)
    return scales, worst, bool(valid), narrow, records


def main():
    result = sorted(map(check, stdin), key=lambda row: (sum(row[0]), row[0]))
    assert len(result) == len({r[0] for r in result}) == 28
    print("Settings, projection passes, all strict passes", len(result),
          sum(r[2] for r in result), sum(r[1] < 1 and r[2] for r in result))
    print("Worst fraction of pR, minimum narrow floor", float(max(r[1] for r in result)),
          min(r[3] for r in result))
    assert all(r[2] and r[3]>=15 for r in result)
    assert sum(r[1]<1 for r in result)==15
    first = result[0]
    assert first[0] == (95, 176, 81, 10, 5, 11)
    assert first[1]<1 and first[3]==18
    print("First setting, fraction of pR, projection, narrow floor",
          first[0], float(first[1]), first[2], first[3])
    for row in first[-1]:
        print(*row)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact verification")
    main()
