"""Bound side information across the whole generalized Fermat list, including related bases."""

from collections import Counter
from decimal import Decimal
from fractions import Fraction
from itertools import combinations, product
from math import gcd

from flint import arb, ctx
import numpy as np

from gfn_discovery_parity_grid import VARIABLE, axis, select, unpack
from gfn_family_column_price import PLANS, WINDOWS, blocks
from prime_thirteen_survival_bound import GRID, RANKS, STEP
from structure import primes_through


def valuations(d, p):
    count = 0
    while d % p == 0:
        count += 1
        d //= p
    return count


def multiplier_check(rows):
    multipliers = sorted({r.d for r in rows})
    assert multipliers == [d for d in range(458, 639, 2) if d % 3]
    odd = primes_through(max(multipliers))[1:]
    profiles = [[valuations(d, p) for p in odd] for d in multipliers]
    totals = Counter()
    histogram = Counter()
    for a, b in combinations(range(len(multipliers)), 2):
        weight = gcd(*(x-y for x, y in zip(profiles[a], profiles[b], strict=True)))
        histogram[weight] += 1
        totals[a] += weight
        totals[b] += weight
    assert histogram == {1: 1825, 2: 4, 3: 1}
    assert len(multipliers) == 61 and max(totals.values()) == 64


def incidence():
    """Count all co-occurrences from the unscreened 2,675 by 2,675 geometry."""
    columns = axis()
    rows = select(columns)
    multiplier_check(rows)
    masks = unpack(r.unique for r in rows)
    triples = np.array([triple for _, triple in columns])
    indicators = np.eye(len(VARIABLE), dtype=np.int64)
    left = indicators[[row.pair for row in rows]].sum(axis=1)
    right = indicators[triples].sum(axis=1)
    pairs = left.T @ (masks.sum(axis=1)[:, None]*left)
    pairs += right.T @ (masks.sum(axis=0)[:, None]*right)
    # Each mixed count is a sum of fewer than 2^23 zeros or ones.
    mixed = masks.astype(np.float64) @ right
    assert np.array_equal(mixed, mixed.astype(np.int64))
    between = left.T @ mixed.astype(np.int64)
    pairs += between + between.T
    singles = pairs.diagonal()
    assert singles.sum() == 5*5_801_814 and np.array_equal(pairs.sum(axis=1), 5*singles)
    only = singles[:, None]-pairs
    cost = pairs*RANKS + only*only.T
    best = cost[triples, np.roll(triples, 1, axis=1)].min(axis=1)
    worst = int(best.argmax())
    assert (worst, columns[worst][1], best[worst]) == (161, (15, 16, 18), 566_113_465_880)
    return int(best[worst])


def small_joint():
    """Test a rectangle with a dependent fourth row and a repeated family."""
    for k in (5, 6, 7, 8, 11):
        joint, centers, foreign = Counter(), Counter(), Counter()
        for x, y, z, d in product(range(k), repeat=4):
            values = (x, (x+2*d) % k, y, z, (y+z-x) % k)
            struck = tuple(t == 0 for t in values)
            observed = tuple(t == r for t, r in zip(values, (1, 1, 1, 1, 2), strict=True))
            joint[struck, observed] += 1
            centers[struck] += 1
            foreign[observed[2:]] += 1
            if all(observed[2:]):
                assert struck[0]
        assert foreign[True, True, True] == k
        for i, j in combinations(range(5), 2):
            count = sum(n for c, n in centers.items() if c[i] and c[j])
            assert count == k*k*(gcd(2, k) if (i, j) == (0, 1) else 1)
        sides = Counter()
        for (_, observed), n in joint.items():
            sides[observed] += n
        variation = sum(abs(k**4*joint[c, y]-centers[c]*sides[y])
                        for c in centers for y in sides)
        tv = Fraction(variation, 2*k**8)
        assert 0 < tv <= Fraction(2*5*(2*5+1), k*k)
        print("Rectangle order and exact joint variation", k, tv)


def price(weight):
    k = WINDOWS*STEP
    width = k//40
    theta = 4/arb(width).log()
    second = theta*(1+arb(width)/k)/(k-1)
    third = theta*(1+arb(2*width)/k)/(2*(k-1)**2)
    depth = 22+arb(k).log()/arb(2).log()
    p = arb("1.781072417990198")*depth/333_192_839
    assert abs(p-arb(str(blocks.depth.GRID.PROBABILITY))*depth) < arb("1e-48")
    plan = PLANS[Decimal(1)]
    mass = p*RANKS
    last = p*(1-p)**(plan.jobs-1)
    print("First k bound, rate, mass, single step", k, p.str(12), mass.str(12), last.str(12))
    for m in (12, 168, GRID):
        tv = mass*((2*(RANKS+3)+250*m)*second + 8*m*m*weight*third)
        print("Shifts, joint variation bound, fraction of last step", m, tv.str(12), (tv/last).str(10))
        debit = arb(3)/(k-1)
        assert tv+2*debit < last
        for target, count in (("0.5", 1_568_194), (str(plan.score), 1_568_597)):
            lo = 1-(1-p)**(count-1)+tv+debit
            hi = 1-(1-p)**count-debit
            assert lo < arb(target) < hi
            print("Target, gross tests, bracketing probabilities", target, count, lo.str(16), hi.str(16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the geometry and probability checks")
    small_joint()
    with ctx.workprec(224):
        price(incidence())
