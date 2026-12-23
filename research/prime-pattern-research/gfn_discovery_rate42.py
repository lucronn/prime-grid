"""Sensitivity of the funded 42-bit prefix policy to shared prime-rate errors."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import product
from math import prod

import numpy as np
from flint import ctx

from gfn_discovery_headroom42 import BASE, WINDOWS, blocks, prefix, quote


WIDTH = D(".05")
HALF = D(".5")


def check_extrema():
    """Exact shared-rate and balanced-rate comparisons on short, dependent lists."""
    # A random orientation gives two equiprobable, complementary lists.
    # Their individual means agree even when shocks within a list differ.
    p = Fraction(1, 5)
    width = Fraction(1, 4)
    q = 1-p
    tests = 0
    for k in range(1, 8):
        low = q+p*width
        high = q-p*width
        minimum = (low*high)**(k//2)*q**(k % 2)
        maximum = (low**k+high**k)/2
        seen = []
        for pattern in product((-1, 0, 1), repeat=k):
            plus = prod(q+p*width*s for s in pattern)
            minus = prod(q-p*width*s for s in pattern)
            seen.append((plus+minus)/2)
            tests += 1
        assert min(seen) == minimum and max(seen) == maximum
        # Check the Hermite majorant on a rational grid for varying variances.
        for i in range(1, 9):
            offset = width*i/8
            center = q-p*offset
            slope = -p*k*center**(k-1)
            curve = (low**k-center**k+slope*(width+offset))/(width+offset)**2
            assert curve >= 0
            for j in range(-8, 9):
                x = width*j/8
                bound = center**k+slope*(x-offset)+curve*(x-offset)**2
                assert (q-p*x)**k <= bound
                tests += 1
    print("Exact short-list and quadratic checks", tests)


def score_curve(n, p):
    """Cache the recovery weights. Only the conditional prime rate varies."""
    recovery = blocks.RECOVERY
    grid = blocks.depth.GRID
    plan = recovery.MASS
    grants = recovery.capacities(n, plan)[0]+5000
    fill = 1-blocks.loss(n)/n
    debit = grid.DEBIT+D(3)/((WINDOWS << 22)-1)
    terms = []
    previous = D(1)
    for gap in plan.gaps:
        k = n-gap
        risk = recovery.pressure(k, plan, (grants, grants), grid.INFLATION)[0]
        assert 0 <= risk <= previous and k >= 3
        terms.append((k, fill*(previous-risk)))
        previous = risk

    def score(rate):
        miss = 1-p*rate
        return sum(weight*(1-miss**k) for k, weight in terms)-debit

    for rate in (1-WIDTH, D(1), 1+WIDTH):
        reference, grants_used = blocks.delivery(n, rate, WINDOWS)
        assert grants == grants_used and abs(score(rate)-reference) < D("1e-45")
    return score


def critical(loss):
    """Bracket the relative change at which the score first falls to one half."""
    left, right = D(0), WIDTH
    assert loss(left) > HALF > loss(right)
    for _ in range(65):
        mid = (left+right)/2
        if loss(mid) >= HALF:
            left = mid
        else:
            right = mid
    assert loss(left) >= HALF > loss(right)
    return left, right


def sensitivity(p, score):
    q = 1-p
    low = score(1-WIDTH)

    def worst(sigma):
        # The two rates are 1-width and 1+offset. Their variance is width*offset.
        offset = sigma**2/WIDTH
        return (offset*low+WIDTH*score(1+offset))/(WIDTH+offset)

    def symmetric(spread):
        return (score(1-spread)+score(1+spread))/2

    assert abs(worst(WIDTH)-symmetric(WIDTH)) < D("1e-50")
    print("Depth, inverse rate, nominal gross, delivery", blocks.depth.depth(WINDOWS),
          1/p, 1-q**BASE, score(D(1)))
    print("Low, high, equal mixture", low, score(1+WIDTH), worst(WIDTH))
    print("Critical downward shift", *critical(lambda shift: score(1-shift)))
    print("Critical symmetric spread", *critical(symmetric))
    print("Critical worst-case standard deviation", *critical(worst))
    balanced = (q**2-(WIDTH*p)**2)**(BASE//2)*q**(BASE % 2)
    print("Best possible gross gain, fraction of one test", q**BASE-balanced,
          (q**BASE-balanced)/(p*q**BASE))


def group_limits(p, score, rows, cells):
    by_row = np.bincount(cells//prefix.SIZE, minlength=len(rows))
    totals = Counter()
    for row, count in zip(rows, by_row, strict=True):
        totals[row.d] += int(count)
    assert len(totals) == 61 and sum(totals.values()) == prefix.SIZE42
    print("Largest multiplier class", totals.most_common(1))
    # The census separately caps the number of copies of a common five-set at 27.
    for limit in (27, max(totals.values())):
        q = 1-p
        inflation = (limit-1)*(WIDTH*p/q)**2/2
        effective = (1-q*inflation.exp())/p
        assert 0 < effective <= 1
        print("Group cap, relative floor, delivery", limit, effective, score(effective))


def matched_mixture(target):
    """Reprice only after locating the two adjacent scores around the target."""
    def mixture(n):
        low, grants = blocks.delivery(n, 1-WIDTH, WINDOWS)
        high, other = blocks.delivery(n, 1+WIDTH, WINDOWS)
        assert grants == other
        return (low+high)/2, grants

    left, right = BASE, 16*blocks.BLOCK
    assert mixture(left)[0] < target < mixture(right)[0]
    while right-left > 1:
        mid = (left+right)//2
        if mixture(mid)[0] < target:
            left = mid
        else:
            right = mid
    before = mixture(left)[0]
    value, grants = mixture(right)
    assert before < target <= value < mixture(right+1)[0]
    print("Adjacent mixture scores", before, value)
    return right, grants, value


def main():
    check_extrema()
    p = blocks.depth.GRID.PROBABILITY*blocks.depth.depth(WINDOWS)
    score = score_curve(BASE, p)
    sensitivity(p, score)
    target = score(D(1))
    jobs, grants, value = matched_mixture(target)
    with redirect_stdout(None):
        _, rows, cells, keys = prefix.inventory()
    group_limits(p, score, rows, cells)

    # Hold every sampled rank fixed. The simultaneous .489 floor also fits
    # the slightly larger final block, so the old shortage charge still covers it.
    limits = prefix.limits(BASE)
    upper = prefix.upper_count(17_207)
    assert upper == 18_278 and (-D(41*upper)/(prefix.DRAWS-1)).exp() > D(".489")
    original = quote(keys, limits, BASE, prefix.CASES[D(1)][1], target)[0]
    assert round(original, 6) == D("95750.485438")
    count, rank = limits[-1]
    assert 489*rank >= 1000*(jobs+blocks.MARGIN)
    assert count+jobs-BASE <= blocks.BLOCK
    limits[-1] = count+jobs-BASE, rank
    updated = quote(keys, limits, jobs, grants, value)[0]
    print("Jobs, grants, final rank, original and stressed T4-years, added years",
          jobs, grants, rank, round(original, 6), round(updated, 6), round(updated-original, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the probability and price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        main()
