"""Bound inverse-height exposure on the cost-ordered, sign-aware GFN list."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import product

import numpy as np

import gfn_cost_order as aggregate
import gfn_doubled_order as grid
import gfn_prime_dependence as models
import gfn_survival_product as units
import gfn_valuation_order as order
from gfn_bases import FLOOR, YEAR


HEIGHT = aggregate.HEIGHT
SPAN = grid.MIXED-order.length(grid.LOW)
MINIMUM = HEIGHT-SPAN
BETA = D(".1490")


def over(mean, variance, threshold):
    """Bound the expected excess above threshold for the rescaled count."""
    gap = threshold-mean
    return ((gap*gap+variance).sqrt()-gap)/2


def valuation_floor(sizes, fit):
    """Minimum valuation sum in any fit entries with these multiplicities."""
    result = 0
    for a, count in enumerate(sizes):
        used = min(fit, count)
        result += a*used
        fit -= used
    return result


def controls():
    tests = truncated = 0
    prices = (0, 1, 1, 2, 3, 4)
    values = (0, 0, 1, 1, 0, 2)
    for flags in product((0, 1), repeat=len(prices)):
        live = [i for i, flag in enumerate(flags) if flag]
        for quota in range(1, 7):
            for budget in (7*quota, 8*quota, 9*quota):
                take = []
                total = 0
                for i in live:
                    if len(take) == quota or total+7+prices[i] > budget:
                        break
                    total += 7+prices[i]
                    take.append(i)
                for level in range(5):
                    size = sum(b <= level for b in prices)
                    fit = min(quota, budget//(7+level))
                    counts = [values[:size].count(a) for a in range(3)]
                    cap = valuation_floor(counts, fit)
                    all_live = sum(values[i] for i in live if i < size)
                    actual = sum(values[i] for i in take if i < size)
                    assert actual >= min(all_live, cap)
                    assert sum(i < size for i in take) >= min(fit, sum(i < size for i in live))
                    truncated += actual < all_live
                    tests += 1
    assert truncated
    print("Prefix controls, truncated valuation cases", tests, truncated)


def inventory(values, bins, mixed):
    levels = int(mixed*SPAN/order.STEP)
    assert levels == 368 and MINIMUM == 332192807
    powers = np.bitwise_count((values & -values)-1).astype(np.int32)
    radix = int(powers.max())+1
    counts = np.bincount(radix*bins.astype(np.int32)+powers, minlength=(int(bins.max())+1)*radix)
    counts = counts.reshape(-1, radix)[:levels+1].cumsum(axis=0)
    assert not counts[-1, 4:].any()
    return counts[:, :4].tolist()


def profile(menu, n, budget, census, fixed_cut):
    selected = []
    best = (D(0), 0)
    simple = D(0)
    for b, counts in enumerate(census):
        size = sum(counts)
        fit = min(n, int(budget/(menu.minimum+b*menu.increment)))
        mean = models.ALPHA*size
        variance = models.VARIANCE*mean
        assert mean < fit
        selected.append((mean, variance.sqrt(), over(mean, variance, fit)))
        total = sum(i*amount for i, amount in enumerate(counts))
        target = BETA*total
        if b == fixed_cut and fit >= size:
            simple = target
        if total:
            cap = valuation_floor(counts, fit)
            maximum = max(i for i, amount in enumerate(counts) if amount)
            bound = target-over(target, maximum*target, cap)
            best = max(best, (bound, b))
    assert best[0] >= simple
    return selected, simple, best


def height_terms(p, mixed):
    def gain(b):
        width = min(D(HEIGHT), MINIMUM+order.STEP*b/mixed)
        return ((1-p)/(1-p*HEIGHT/width)).ln()
    hazards = [gain(b) for b in range(370)]
    assert hazards[-1] == 0
    return hazards[0], [a-b for a, b in zip(hazards, hazards[1:])]


def bonus(n, p, profile_data, hazard_data, valuation, premium, mixed):
    delta, steps = hazard_data
    mean = sd = excess = D(0)
    for weight, (m, sigma, lost) in zip(steps, profile_data, strict=True):
        mean += weight*m
        sd += weight*sigma
        excess += weight*lost
    extra = p*premium*valuation/(HEIGHT*(1-p)*mixed)
    improvement = 1-(-mean).exp()-sd*sd/2-excess+(-n*delta).exp()*extra
    return (1-p)**n*improvement


def compare(menu, census, retry, fixed, mixed, premium, rate, baseline, reference):
    law = models.sign_law(rate)
    p = models.prime_rate(rate)
    fixed_cut = 222 if rate == 1 else 223
    mean = models.ALPHA*grid.LIVE
    terms = height_terms(p, mixed)

    @cache
    def packed(n):
        budget, extra, _ = menu.charge(n, law)
        fill = 1-(extra+order.hinge(n, mean, models.VARIANCE))/n
        data = profile(menu, n, budget, census, fixed_cut)
        return budget, fill, data

    def score(n, mode, probability=p):
        _, fill, (prefix, simple, best) = packed(n)
        if mode == "shortest":
            probability *= D(HEIGHT)/MINIMUM
        result = (1-(1-probability)**n)*fill-models.DEBITS-models.TAIL
        if mode in ("uniform", "shortest"):
            return result
        if mode == "fixed":
            assert simple > 0
        credit = {"monotone": D(0), "fixed": simple, "weighted": best[0]}[mode]
        hazard = terms if probability == p else height_terms(probability, mixed)
        return result+bonus(n, probability, prefix, hazard, credit, premium, mixed)

    for mode in ("uniform", "monotone", "fixed", "weighted", "shortest"):
        n = baseline
        for _ in range(4):
            change = (FLOOR-score(n, mode))/(p*(1-p)**n)
            n += int(change.to_integral_value(rounding="ROUND_CEILING"))
        previous = score(n-1, mode)
        result = score(n, mode)
        assert previous < FLOOR <= result
        budget, _, (_, simple, best) = packed(n)
        with redirect_stdout(None):
            cap = aggregate.check_pressure(n)
        years = (budget+retry*cap+fixed+order.ORDER_FEE)/YEAR+aggregate.SCREEN
        print(mode, n, round(previous, 13), round(result, 13), cap, round(years, 8),
              "saved", round(reference-years, 8))
        if mode == "uniform":
            assert abs(years-reference) < D("1e-7")
        if mode == "weighted":
            assert reference-years > 100
            print("Valuations fixed, weighted, cutoff, budget, %, speedup", simple,
                  round(best[0], 7), best[1], round(budget, 5),
                  round(100*(1-years/reference), 7), round(reference/years, 9))
    # Bracket the marginal decrease erasing the gain at the old quota.
    lo, hi = 0, 5000
    while hi-lo > 1:
        middle = (lo+hi)//2
        if score(baseline, "weighted", p*(1-D(middle)/1_000_000)) >= FLOOR:
            lo = middle
        else:
            hi = middle
    assert score(baseline, "weighted", p*(1-D(lo)/1_000_000)) >= FLOOR
    assert score(baseline, "weighted", p*(1-D(hi)/1_000_000)) < FLOOR
    print("Relative rate decrease, last passing and next failing ppm", lo, hi)


def run():
    controls()
    assert (-D("1.901667")-D(1)/510).exp() > BETA
    with redirect_stdout(None):
        mixed, plain = grid.two_term_rates()
    premium = grid.L*(plain-mixed)
    assert premium > 0
    values, _, bins, menu, retry, fixed = units.price_inputs()
    census = inventory(values, bins, mixed)
    for cutoff in (222, 223, 265, 368):
        print("Bin, valuation counts", cutoff, census[cutoff])
    for rate, baseline, reference, _ in models.RATES:
        compare(menu, census, retry, fixed, mixed, premium, rate, baseline, reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
