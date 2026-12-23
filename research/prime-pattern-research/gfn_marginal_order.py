"""Robust cost ordering with expected prefix supplies and aggregate variance only."""

from bisect import bisect_left
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from itertools import accumulate, product

import numpy as np

import gfn_cost_order as aggregate
import gfn_survival_product as units
import gfn_valuation_order as order
from gfn_bases import DEBIT, FLOOR, YEAR
from gfn_joint_quota import Terms


class SortedCosts:
    """Integer increments in ascending order with run-length encoded ranks."""

    def __init__(self, sizes):
        self.levels = [i for i, size in enumerate(sizes) if size]
        self.ends = list(accumulate(sizes[i] for i in self.levels))
        self.sums = list(accumulate(i*sizes[i] for i in self.levels))
        self.population = self.ends[-1]

    def prefix(self, rank):
        i = bisect_left(self.ends, rank)
        return self.sums[i]-self.levels[i]*(self.ends[i]-rank)

    def window(self, start, n):
        return self.prefix(start+n)-self.prefix(start)

    def pivot(self, k, delta):
        """Solve sum_{i<=k} (t-price_i)+ = delta exactly."""
        for i, (price, end) in enumerate(zip(self.levels, self.ends, strict=True)):
            if price*end-self.sums[i] >= delta:
                if not i:
                    return Fraction(price)
                return Fraction(delta+self.sums[i-1], self.ends[i-1])
            if end >= k:
                break
        return Fraction(delta+self.prefix(k), k)

    def weight(self, t):
        i = bisect_left(self.levels, t)
        return t*self.ends[i-1]-self.sums[i-1] if i else Fraction(0)

    def slopes(self, k, n, t):
        # For j > k the jth difference is at most price[n+j]-max(t,price[k+1]).
        # Express these nondecreasing upper slopes as a positive sum of hinges.
        last = max(t, self.levels[bisect_left(self.ends, k+1)])
        start = k+n
        for i in range(bisect_left(self.ends, start+1), len(self.ends)):
            price = self.levels[i]
            if price > last:
                yield self.population-start+n, price-last
                last = price
            start = self.ends[i]


def ceiling(x):
    return int(x.to_integral_value(rounding=ROUND_CEILING))


def decimal(x):
    return D(x.numerator)/x.denominator


def controls():
    cases = missing_residual = missing_ceiling = 0
    menus = ((0, 0, 1, 4, 4, 5, 5), (0, 2, 4, 6, 8, 10, 10),
             (1, 1, 1, 1, 2, 5, 22), (1, 1, 1, 2, 2, 2, 2, 2), (0,)*7)
    for items in menus:
        c = len(items)
        prices = SortedCosts([items.count(j) for j in range(max(items)+1)])
        for s0 in range(1, c):
            k = c-s0
            for n in range(1, s0+1):
                base = sum(items[:n])
                budget = 7*n+base
                delta = sum(items[k:k+n])-base
                t = prices.pivot(k, delta)
                discounts = [max(0, t-v) for v in items]
                assert sum(discounts[:k]) == delta and sum(discounts) == prices.weight(t)
                slopes = list(prices.slopes(k, n, t))
                maximum = (sum(items[-n:])-base+6)//7
                win = [1-Fraction(9, 10)**j for j in range(n+1)]
                for flags in product((0, 1), repeat=c):
                    live = [v for v, flag in zip(items, flags, strict=True) if flag]
                    s = len(live)
                    excess = max(0, sum(live[:n])-base)
                    covered = sum(w for w, f in zip(discounts, flags, strict=True) if not f)
                    residual = sum(d*max(0, h-s) for h, d in slopes)
                    assert excess <= covered+residual
                    missing_residual += excess > covered
                    fit = max(j for j in range(min(s, n)+1) if 7*j+sum(live[:j]) <= budget)
                    loss = (excess+6)//7
                    assert loss <= maximum and n-fit <= max(n-s, loss)
                    missing_ceiling += n-fit > max(n-s, excess//7)
                    charge = win[n]*max(n-s, 0)/n
                    if maximum:
                        charge += (win[n]-win[max(0, n-maximum)])*min(loss, n)/min(maximum, n)
                    assert win[n]-win[fit] <= charge
                    cases += 1
    print("Controls, omitted residual and omitted rounding failures",
          cases, missing_residual, missing_ceiling)
    assert missing_residual and missing_ceiling


def law_parameters(law, population):
    alpha = D(str(law.supply))*32/79
    probability = D("1.781072417990198")*D(str(law.rate))*79/aggregate.HEIGHT
    return alpha, alpha*population, 1-probability, law.debits*DEBIT+aggregate.EXTRA


def offer(prices, menu, law, n, verbose=False):
    c = prices.population
    alpha, mean, miss, debits = law_parameters(law, c)
    center = int(mean)
    k = c-center
    assert 0 < n <= center < c
    base = prices.prefix(n)
    budget = n*menu.minimum+base*menu.increment
    t = prices.pivot(k, prices.window(k, n)-base)
    weighted = (1-alpha)*decimal(prices.weight(t))
    residual = sum(decimal(d)*order.hinge(h, mean, law.spread) for h, d in prices.slopes(k, n, t))
    maximum = ceiling(menu.increment*(prices.window(c-n, n)-base)/menu.minimum)
    assert 0 < maximum <= n
    expected = 1+(weighted+residual)*menu.increment/menu.minimum
    short = order.hinge(n, mean, law.spread)
    full = 1-miss**n
    penalty = (miss**(n-maximum)-miss**n)*expected/maximum
    score = full*(1-short/n)-penalty-debits
    if verbose:
        print("Pivot, weighted units, residual, count shortfall, mean and maximum price losses",
              *(round(v, 7) for v in (decimal(t), weighted, residual, short, expected, maximum)))
    return score, budget


def adverse_windows(prices, law, overlap):
    c = prices.population
    alpha, mean, _, _ = law_parameters(law, c)
    s = ceiling(mean)
    blocks, remainder = divmod(c, s)
    assert 0 <= overlap < blocks
    arms = [(i*s, s) for i in range(overlap+1)]
    arms.append((overlap*s+remainder, remainder))
    arms += [(c-i*s, s) for i in range(1, blocks-overlap)]
    assert sum(weight for _, weight in arms) == c
    # Both sides are linear between these integer knots.
    for rank in {0, c, *(r for j, _ in arms for r in (j, j+s))}:
        mass = sum(w*min(s, max(0, rank-j)) for j, w in arms)
        assert mass >= rank*s and D(s) >= alpha*c
    return arms


def adverse(prices, menu, law, arms, n, verbose=False):
    c = prices.population
    _, mean, miss, debits = law_parameters(law, c)
    assert n <= ceiling(mean)
    budget = n*menu.minimum+prices.prefix(n)*menu.increment
    failures = D(0)
    counts = []
    for start, weight in arms:
        low, high = 0, n+1
        while high-low > 1:
            middle = (low+high)//2
            amount = middle*menu.minimum+prices.window(start, middle)*menu.increment
            if amount <= budget:
                low = middle
            else:
                high = middle
        failures += weight*miss**low/c
        counts.append((start, weight, low))
    if verbose:
        print("Adverse (start, weight numerator, fits), net score", counts, round(1-failures-debits, 13))
    return 1-failures-debits


def compare(prices, menu, law, old, retry, fixed):
    def bill(n, amount):
        cap = aggregate.check_pressure(n)
        return (amount+retry*cap+fixed+order.ORDER_FEE)/YEAR+aggregate.SCREEN

    seed = order.grid.rectangle.quota(79, law, prices.population, extra_debit=aggregate.EXTRA)[0]
    score, _, pivot, _ = aggregate.score(seed, law)
    assert aggregate.score(seed-1, law)[0] < FLOOR <= score
    prior, binding = old.exact(seed, pivot, prices.population)
    reference = bill(seed, order.pool.upward(prior))
    with redirect_stdout(None):
        prefix_n, prefix_amount = order.capped(menu, law, seed)
    prefix = bill(prefix_n, prefix_amount)
    print("Aggregate jobs, binding, bill, prefix jobs and bill",
          seed, binding, round(reference, 8), prefix_n, round(prefix, 8))
    low, high = seed-1, seed+10000
    while high-low > 1:
        middle = (low+high)//2
        if offer(prices, menu, law, middle)[0] < FLOOR:
            low = middle
        else:
            high = middle
    before = offer(prices, menu, law, low)[0]
    after, budget = offer(prices, menu, law, high, True)
    assert before < FLOOR <= after
    total = bill(high, budget)
    print("Jobs, previous, score, seconds, bill",
          high, round(before, 13), round(after, 13), round(budget, 5), round(total, 8))
    print("Saving, %, speedup, remaining gap, gate", round(reference-total, 8),
          round(100*(1-total/reference), 8), round(reference/total, 9),
          round(total-prefix, 8), reference-total >= 40)
    _, mean, _, _ = law_parameters(law, prices.population)
    thresholds = []
    for overlap in range(prices.population//ceiling(mean)):
        arms = adverse_windows(prices, law, overlap)
        assert adverse(prices, menu, law, arms, high, verbose=True) >= after
        left, right = 0, high
        while right-left > 1:
            mid = (left+right)//2
            if adverse(prices, menu, law, arms, mid) < FLOOR:
                left = mid
            else:
                right = mid
        previous = adverse(prices, menu, law, arms, left)
        score = adverse(prices, menu, law, arms, right)
        assert previous < FLOOR <= score
        thresholds.append(right)
        print("Overlap, threshold, before, after", overlap, right, round(previous, 13), round(score, 13))
    lower = max(thresholds)
    adverse_price = bill(lower, lower*menu.minimum+prices.prefix(lower)*menu.increment)
    print("Adverse threshold, cost, gap", lower, round(adverse_price, 8), round(total-adverse_price, 8))


def run():
    controls()
    _, _, bins, menu, retry, fixed = units.price_inputs()
    sizes = np.bincount(bins).tolist()
    prices = SortedCosts(sizes)
    old = aggregate.Prices.from_histogram(menu.minimum, menu.increment, sizes)
    for law in (Terms(), order.pool.STRESS):
        compare(prices, menu, law, old, retry, fixed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
