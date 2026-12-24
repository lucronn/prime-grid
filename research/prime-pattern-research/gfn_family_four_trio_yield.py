"""Which prime rates pay for the T4 screen, and could the current labels distinguish them?"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np
from flint import arb, ctx

import gfn_family_four_trio_price as price
from gfn_family_four_trio_price import STATIC, decimal, pilot, roots

height = roots.height
heights, margin = height.heights, height.margin
check = height.check
MILLION = 10**6
LOG = Path(__file__).with_name("gfn_family_four_trio.txt")


def stock(paths):
    """Use both implementations of subset credit, and the frozen price order."""
    reference = height.independent.build(paths)
    classes, samples, hazard, variance, fees = margin.order.prepare(paths)
    budget, rows, slopes = margin.costs(classes, samples, hazard, variance)
    funded = margin.independent(paths)(STATIC)
    live = np.memmap(paths[0], mode="r", dtype="<u8")
    shortest, _, tallest = heights.fourth_heights(live)
    discounts, _, tall, short = height.subset_tables(rows, samples, variance)
    floors = np.asarray(budget.floors)
    steps = heights.staircase(budget.floors, [slopes[key] for _, key, _ in rows])
    credits = heights.staircase(budget.floors, [p-margin.primary.RATIO*slopes[key]
                                                 for p, key, _ in rows])

    costs = pilot.inventory(paths)
    caps = [cache(pilot.largest(costs, i)) for i in range(1, 4)]
    for tick in range(height.FIRST, height.LAST+1):
        windows = height.windows_at(tick)
        bits = heights.MENU.grid.BITS(4*windows)
        debit = heights.SCREEN.DEBIT+D(256)/((windows << 22)-1)
        credit = height.envelope(discounts, tall, floors, short, tick)
        trial = heights.Inventory(bits, debit, shortest, tallest, D(budget.loss), credit)
        yield tick, windows, trial, reference, funded, fees, steps, credits, caps


def affordable(bill, limit):
    low, high = 1_500_001, check.audit.CAP
    assert bill(low) <= limit < bill(high)
    while high-low > 1:
        mid = (low+high)//2
        if bill(mid) <= limit:
            low = mid
        else:
            high = mid
    assert bill(low) <= limit < bill(high)
    return low


def required(trial, reference, tick, jobs, sign):
    """First passing ppm at this quota. Exclude any rescue by a smaller quota."""
    def effective(ppm):
        return sign*ppm/MILLION

    def score(ppm):
        return trial.scores(jobs, effective(ppm), "prefix")

    low, high = 940000, 1060000
    while high-low > 1:
        mid = (low+high)//2
        if score(mid) < height.TARGET:
            low = mid
        else:
            high = mid
    before, after = score(low), score(high)
    assert before < height.TARGET <= after
    height.exclude_earlier(trial, effective(low), jobs)
    for ppm, result in ((low, before), (high, after)):
        height.verify_delivery(trial, effective(ppm), jobs, result, tick, reference)
    return high


def compare(paths, screens, control, factors, setup, interval):
    winners = {}
    for tick, windows, trial, reference, funded, fees, steps, credits, caps in stock(paths):
        sign, _ = height.sign_multiplier(windows, True)
        # The screening bill depends only on depth. Share the other charges
        # between prices and budgets at this depth.
        @cache
        def reserve(jobs):
            grants = check.retry_count(jobs)
            fixed, late = margin.primary.base_fees(jobs, windows, fees)
            retry = pilot.square.PREMIUM*grants*pilot.square.SPAN*pilot.RAW
            plan = margin.Plan(tick, jobs, grants, windows, steps(jobs), credits(jobs),
                               retry, fixed+margin.order.SORT-retry, late)
            return pilot.reserve(plan, plan.bill(STATIC, 0), caps, setup, interval)

        for name, factor in factors.items():
            for policy, (screen, _) in screens.items():
                surcharge = sum(screen.charges(windows))

                def bill(jobs):
                    return reserve(jobs).quote(factor, STATIC)+surcharge

                for saving in (0, 1):
                    limit = control*F(100-saving, 100)
                    jobs = affordable(bill, limit)
                    for n in (jobs, jobs+1):
                        assert reserve(n).plan.grants == margin.primary.grants(n)
                        price.verify(bill(n), reserve(n), screen, factor, (setup, interval), funded)
                    ppm = required(trial, reference, tick, jobs, sign)
                    key = name, policy, saving
                    record = ppm, tick, jobs
                    winners[key] = min(winners.get(key, record), record)
    assert len(winners) == 8
    return winners


def replacement_check():
    """Compare all triples of strikes with the independent law on the same marginals."""
    masks = range(8)
    # Each equally likely draw is a 3-bit mask, including possible repeats.
    for draws in product(masks, repeat=3):
        original = [F(draws.count(mask), 3) for mask in masks]
        prob = [sum(original[m] for m in masks if (m >> i) & 1) for i in range(3)]
        independent = []
        for mask in masks:
            mass = F(1)
            for i, p in enumerate(prob):
                mass *= p if (mask >> i) & 1 else 1-p
            independent.append(mass)
        assert sum(independent) == 1
        variation = sum(abs(a-b) for a, b in zip(original, independent, strict=True))/2
        bound = sum(m.bit_count()*(m.bit_count()-1)*(original[m]+independent[m]) for m in masks)
        assert variation <= bound
    print("Correlated gate cases checked", 8**3)


def tails(p):
    """P(X>4) and P(X=4) by summation and separately by interval arithmetic."""
    n = height.POPULATION
    mass = (1-p)**n
    total = mass
    for j in range(1, 5):
        mass *= (n+1-j)*p/(j*(1-p))
        total += mass
    x = arb(str(p))
    more = x.beta_lower(5, n-4, regularized=True)
    four = x.beta_lower(4, n-3, regularized=True)-more
    for dec, ball in ((1-total, more), (mass, four)):
        assert abs(arb(str(dec))-ball) < arb("1e-45")
    return 1-total, mass


def divergence(p, q):
    return p*(p/q).log()+(1-p)*((1-p)/(1-q)).log()


def power(ppm, correlated):
    """Upper-tail randomized test for the higher of two relative yields."""
    unit = D("1.781073")*85/332_192_807
    error = D(0)
    if correlated:
        unit *= D("1.000251")
        assert D(".000250").exp() < D("1.000251")
        t = 1 << 58
        rho = 1-D(1)/t
        pairs = height.POPULATION*(height.POPULATION-1)//2
        joint = (D("1.06")*unit/rho)**2*(D(256)/((t-1)*rho**2)).exp()
        error = D("5e-15")
        assert 2*257*pairs*joint/(t-1) < error
    assert 940000 <= ppm <= 1060000 and ppm != MILLION
    a, b = sorted((unit, unit*ppm/MILLION))
    above, mass = tails(a)
    fraction = (D(".05")+error-above)/mass
    assert 0 < fraction < 1
    more, at = tails(b)
    ceiling = more+fraction*at+error
    assert D(".05") < ceiling < D(".80")
    # For the independent experiment, even the full binomial count has
    # at most n times the divergence of a single highest-rate label.
    ceiling = ceiling.quantize(D("1e-12"), rounding=ROUND_CEILING)
    if correlated:
        return ceiling
    p, q = sorted((F(1), F(ppm, MILLION)))
    rate = arb(1781073)*85/(MILLION*332_192_807)
    required = divergence(arb(4)/5, arb(1)/20)
    per_label = divergence(rate*q.numerator/q.denominator, rate*p.numerator/p.denominator)
    needed = (required/per_label).ceil().unique_fmpz()
    assert needed is not None
    return ceiling, int(needed)


def run(paths):
    with redirect_stdout(None):
        screens = price.checked_screens(LOG)
        factors, setup, interval = pilot.clocks(price.PILOT.read_text())
        control = height.control_prices()[2]
        winners = compare(paths, screens, control, factors, setup, interval)
    replacement_check()
    print("Verified 49 depths and", len(winners)*49, "adjacent price and yield cutoffs")
    limit, needed = power(990000, False)
    print("99% vs nominal, independent and correlated ceilings, label floor",
          limit, power(990000, True), needed)
    print("Arithmetic, screen, saving %, yield ppm, depth bits, jobs, "
          "independent and correlated ceilings, label floor")
    for key, (ppm, tick, jobs) in winners.items():
        # Test the farther endpoint of the one-ppm bracket.
        edge = ppm-1 if ppm <= MILLION else ppm
        limit, needed = power(edge, False)
        print(*key, ppm, tick/16, jobs, limit, power(edge, True), needed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the price, probability and interval checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit inventory and both rank streams")
    with ctx.workprec(224), localcontext(prec=70):
        run(parser.parse_args().paths)
