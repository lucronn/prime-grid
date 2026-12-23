"""Charge shortfalls in mixed-bit units after the full shift-four screen."""

from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, ROUND_FLOOR, localcontext
from functools import cache
from itertools import accumulate, pairwise, product
from math import prod

from flint import ctx

import gfn_wave_final as final
from gfn_cell_budget import carry, tariff
from gfn_inverse_price import Campaign
from gfn_wave_slots import WIDTHS


P = 320_000_000
EXTRA = D("16e-9")
RATES = (D("6.48008869930816857"), D("6.51993273160819188"))
SCREEN = D("1517.5431112106")
YEAR = final.campaign.YEAR


@dataclass(frozen=True)
class Reference:
    density: D
    required: D
    jobs: int
    retries: int
    width: int
    blocks: int
    total: D


@dataclass(frozen=True)
class ExtraBand:
    """Incremental log lift for any prefix, after separately reducing supply floors."""
    mass_floor: D
    twice_deficit: D
    sample_risk: D

    def exposure(self, count):
        return self.mass_floor*max(0, count-self.twice_deficit)/2


NO_EXTENSION = ExtraBand(D(0), D(0), D(0))


REFERENCES = (
    Reference(D(1), D(".500088250030704"), 1570087, 3127740, 734219754808, 8197557,
              D("112770.0205714495")),
    Reference(D(".99"), D(".500088407581535"), 1585954, 3159272, 736371552040, 8246607,
              D("113893.8080803523")),
)


def losses(counts, goals, widths):
    return sum((a-b)*max(0, t-n) for (a, b), t, n in
               zip(pairwise(widths), goals[:-1], counts[:-1], strict=True))


def select(credits, cap, target, price):
    """Greedily accept a row if the guaranteed full charge still fits."""
    unspent = price*cap-target
    assert unspent >= 0
    for paid, credit in enumerate(credits[:cap]):
        if unspent < price-credit:
            return paid
        unspent -= price-credit
    return min(len(credits), cap)


def hit_bounds(k, p, a, total, missing, loss):
    miss = (1-p*(total/k).exp())**k
    reciprocal = (1-a)**(-k)
    union = 1-miss-a*(missing+loss)
    chord = 1-miss-miss*(reciprocal-1)*missing/k-a*reciprocal*loss
    return union, chord


def controls():
    widths = (9, 8, 5, 2)
    p = D(".04")
    a = p*final.DUMMY.exp()
    scale = D(10000)
    trims = better = checks = 0
    for mask in product((0, 1), repeat=8):
        actual = [widths[i//2] for i, flag in enumerate(mask) if flag]
        counts = [sum(mask[:i]) for i in (2, 4, 6, 8)]
        prefix = list(accumulate(actual, initial=0))
        for goals, price in product(((1, 2, 3, 4), (1, 3, 4, 5), (2, 3, 3, 3)), (11, 80)):
            cap = goals[-1]
            target = final.width(cap, goals, widths)
            paid = select(actual, cap, target, price)
            feasible = [k for k, credit in enumerate(prefix[:cap+1])
                        if price*k-credit <= price*cap-target]
            assert paid == max(feasible)
            trims += paid < min(cap, len(actual))
            slot = cap-max(0, max(t-n for t, n in zip(goals, counts, strict=True)))
            assert slot <= paid
            better += slot < paid
            deficit = losses(counts, goals, widths)
            gap = price-widths[0]
            assert cap-paid <= max(cap-len(actual), (deficit+gap-1)//gap)
            for k in range(1, cap+1):
                d = min(k, cap-paid)
                credit = final.width(k, goals, widths)
                assert prefix[k-d] >= credit-d*widths[0]-deficit
                total = D(credit)/scale+k*D(".053")
                assert total/k < final.DUMMY
                union, chord = hit_bounds(k, p, a, total, d, D(deficit)/scale)
                actual_hit = 1-prod(1-p*(D(w)/scale+D(".053")).exp() for w in actual[:k-d])
                assert max(union, chord) <= actual_hit+D("1e-45")
                checks += 1
    assert trims and better
    print("Checkpoints, width trims, longer than slots", checks, trims, better)


def prefix_floors():
    gram = final.gram
    sample = final.mass.sample
    columns, _, positive, moment = gram.OBSERVED[83]
    turns, scale = gram.strata(False)
    late = final.upper(gram.DRAWS, columns, gram.DRAWS)*len(turns)*gram.ALLOWED/scale
    bias = final.upper(gram.ROWS, positive, columns*gram.ROWS)
    pairs = gram.ROWS//2
    square = final.upper(pairs, moment, columns**2*pairs)
    fraction = final.upper(sample.TRIALS, sample.OBSERVED[0], sample.TRIALS)
    quarter = (fraction*sample.BLOCKS*sample.ALLOWED+sample.PERIOD)/sample.START
    assert 2*len(final.SURVIVORS)*gram.RISK <= EXTRA
    stake = D(".05")

    def excess(count, m, positive_part, second):
        penalty = stake*positive_part-(stake+(1-stake).ln())*second.sqrt()
        log_bound = gram.RISK.ln()/m-penalty*gram.POPULATION/count
        return (1-log_bound.exp())/(2*stake)

    rates = []
    for n in final.SURVIVORS:
        early_bias = excess(n, final.wave.STATS[0], D(".002436838426310"), D(".000687653008071"))
        late_bias = excess(n, columns, bias, square)
        # One remainder over the full range starting at 46 bits suffices.
        price = D("1.10616559472751")*(D(".5")+early_bias)+late*(D(".5")+late_bias)
        rate = (-price-quarter-D(1)/(2*(final.FIRST-1))).exp()
        rates.append(rate.quantize(D("1e-10"), rounding=ROUND_FLOOR))
    assert rates == sorted(rates) and rates[0] >= D(".5324394399")
    print("Prefix mean floors", *(str(r) for r in rates))
    return rates


def allocation(cap, rates, offset, counts=final.SURVIVORS, widths=WIDTHS):
    targets = []
    hinges = []
    for n, rate in zip(counts, rates, strict=True):
        mean, variance = rate*n, final.VARIANCE*n
        target = min(cap, int(mean+offset*variance.sqrt()))
        targets.append(target)
        gap = mean-target
        hinges.append(((variance+gap*gap).sqrt()-gap)/2)
    assert targets[-1] == cap and targets == sorted(targets)
    deficit = sum((hi-lo)*h for (hi, lo), h in zip(pairwise(widths), hinges[:-1], strict=True))
    length_loss = hinges[-1]+1+deficit/(P-widths[0])
    return targets, deficit, length_loss


def fixed_debit():
    return (final.RECOVERY.RESIDUAL+final.campaign.budget.TAIL+D("1e-19")
            +final.campaign.pool.DEBIT+final.mass.DEBIT+final.DEBIT
            +final.EXTRA_RISK+EXTRA+D("1e-30"))


def score(cap, rates, density, offset, counts=final.SURVIVORS, widths=WIDTHS, *, band=NO_EXTENSION):
    targets, deficit, length_loss = allocation(cap, rates, offset, counts, widths)
    p = final.campaign.budget.models.prime_rate(density)
    a = p*final.DUMMY.exp()
    largest_slope = (final.INTERCEPT+final.SLOPE*final.MAX_A+band.mass_floor)/2
    assert largest_slope+widths[0]/final.HEIGHT < final.DUMMY
    costs, rows = final.checkpoints(cap)
    result = -fixed_debit()-band.sample_risk
    for k, weight, exposure in rows:
        total = exposure+band.exposure(k)+final.width(k, targets, widths)/final.HEIGHT
        assert 0 < total < k*final.DUMMY
        bounds = hit_bounds(k, p, a, total, length_loss, deficit/final.HEIGHT)
        result += weight*max(bounds)
    return result, targets, costs, deficit, length_loss


def crossing(ref, rates, previous, groups, counts=final.SURVIVORS, widths=WIDTHS, radius=500,
             *, band=NO_EXTENSION, scorer=score):
    @cache
    def grid(cap):
        rows = []
        for j in range(-8, 9):
            offset = D(j)/4
            value, targets, costs, deficit, missing = scorer(
                cap, rates, ref.density, offset, counts, widths, band=band)
            width = final.width(cap, targets, widths)
            plan = replace(previous, jobs=cap, intended=cap, score=value, width=width,
                           high=final.wave.upper_blocks(cap, groups), low=3*cap, retries=costs[0])
            rows.append((plan, offset, deficit, missing, costs[1], targets))
        return rows

    def best(cap):
        return max(row[0].score for row in grid(cap))

    lo, hi = ref.jobs-radius, ref.jobs+radius
    assert best(lo) < ref.required <= best(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if best(mid) < ref.required:
            lo = mid
        else:
            hi = mid
    assert best(lo) < ref.required <= best(hi)
    passing = [row for row in grid(hi) if row[0].score >= ref.required]
    selected = min(passing, key=lambda row: row[0].price(*RATES).total)
    maximum = max(grid(hi), key=lambda row: row[0].score)
    return selected, best(lo), maximum[0].score, maximum[1]


def search(ref, rates, previous, groups):
    selected, prior, best, best_offset = crossing(ref, rates, previous, groups)
    plan, offset, deficit, missing, slow, targets = selected
    price = plan.price(*RATES)
    total = price.total+3*final.DAY
    saved = ref.total-total
    print("Cap, best score offset, least fee offset, targets", plan.jobs, best_offset, offset, targets)
    print("Best prior, best current, selected", *(round(v, 16) for v in
          (prior, best, plan.score)))
    print("Deficit, length loss, bits, blocks, retries, slow",
          round(deficit, 6), round(missing, 10), plan.width, plan.high, plan.retries, slow)
    print("Initial, retries, total, saved, percent, ratio", *(round(v, 10) for v in
          (price.primary, price.retries, total, saved, 100*saved/ref.total, ref.total/total)))
    return saved


def study():
    controls()
    with redirect_stdout(None):
        final.wave.certify()
        bill = replace(tariff(4, carry.prices()), screen=SCREEN)
    assert P < carry.MIXED and RATES[1] > RATES[0] > 0 and bill.overhead > 0
    groups = [final.limits(t) for t in (1642053, 1062879, 587870, 236528, 83482, 23780)]
    rates = prefix_floors()
    for ref in REFERENCES:
        previous = Campaign(ref.density, ref.jobs, ref.jobs, ref.retries, ref.required,
                            ref.width, 3*ref.jobs, ref.blocks, bill)
        old = previous.price(*RATES).total+2*final.DAY
        assert abs(old-ref.total) < D("1e-8"), (old, ref.total)
        print("Density and baseline", ref.density, round(old, 10))
        print("Uniform floor")
        uniform = search(ref, [D(".5324394399")]*len(rates), previous, groups)
        print("Separate floors")
        gain = search(ref, rates, previous, groups)
        print("Improvement from separate floors, clears gate", round(gain-uniform, 8), gain > 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable campaign checks")
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        study()
