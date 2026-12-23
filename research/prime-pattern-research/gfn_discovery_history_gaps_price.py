"""Price a deeper screen at fixed discovery odds using the wider unsplit controls."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, ROUND_FLOOR, localcontext
from fractions import Fraction as F

from flint import arb, ctx

import gfn_skip_slope_price as exact
from gfn_discovery_history_price import archive
from gfn_quarter_grh import kernel
from gfn_wave_bisect_price import PLANS
from gfn_wave_fifth import extra, final, plan_at, price, shared


A = 1 << 24
START = 13 << 80
DEPTHS = (84, 85, 88, 93)


def error(u, h):
    zeros = A*arb("133.981428")/(u.sqrt()*u.log())
    trivial = A/(u*u.log()*(1-u**-2))
    return h/(2*u.log())+zeros+trivial


def log_bounds(bits):
    """Conditional on RH and the same character GRH as the quarter-band calculation."""
    x, y = arb(START), arb(2)**bits
    h = arb(36)/100_000
    t, z = x*(-h).exp(), y*(-h).exp()
    assert x*h.exp() < z

    main = (y.log()/x.log()).log()
    powers = 2*A/x+2/x.sqrt()+3*A/x.root(3)**2+2/x
    low = main-error(x, h)-error(z, h)-powers
    high = (main+error(t, h)+error(y, h))*x/(x-1)+1/(2*(x/A-1))
    assert 0 < low < high
    return low, high


def floor_factor(value):
    ticks = (value.exp()*10**24).floor().unique_fmpz()
    assert ticks is not None
    factor = D(int(ticks))/10**24
    assert arb(str(factor)) < value.exp()
    return factor


def ceiling(original, budget, screen, seconds, max_width):
    """Relax the score and the serial price for every realizable cutoff through 93."""
    x, h = arb(START), arb(36)/100_000
    log_two = arb(2).log()
    depth = x.log()/log_two
    excess = (error(x*(-h).exp(), h)+error(x, h))*x/(x-1)
    excess += (93/depth).log()/(x-1)+1/(2*(x/A-1))
    assert excess < arb(".000026")
    assert original.score > D(".500088")
    assert final.RECOVERY.RESIDUAL+final.DEBIT >= D(".003014")
    needed = -(1-arb(".500088")-arb(".003014")).log()
    p = final.campaign.budget.models.prime_rate(original.density)
    upper = (arb(str(p))+arb("1e-50"))*arb(".060026").exp()
    assert upper*93/depth < 1

    # The serial maximum always includes full length, 3C blocks, all fast retries.
    # Price that vertex on 100 jobs with the most generous credit and fewer retries.
    recovery = final.RECOVERY
    assert 318*(arb(str(recovery.pool.ONE)).exp()-1) > arb("1.98")
    assert recovery.PAIRED.adjustment+5000 > 0
    relaxed = replace(original, jobs=100, intended=100, retries=198,
                      width=100*max_width, low=300, high=300)
    plain = 100*(exact.carry.PLAIN+3*exact.carry.L)
    vertices = {v for v in exact.envelopes(relaxed, 0) if v.plain == plain}
    assert len(vertices) == 2
    base = F(original.bill.fixed)+F(shared.YEAR)*F(original.bill.screen)+4*86400
    unit = (exact.years(vertices, exact.REFERENCE)-base/F(shared.YEAR))/100
    fee = arb(unit.numerator)/unit.denominator
    year = 31_557_600
    assert year == shared.YEAR == exact.YEAR
    fixed = arb(base.numerator)/base.denominator/year+arb(str(screen))+4/arb("365.25")
    assert fee > 0 and seconds > D("63.9155e-9")
    cost = x/A*arb("63.9155e-9")/year
    # For d >= 0 use 1/(1+d/b0) >= 1-d/b0 and 2^d >= 1+z+z^2/2, z=d log 2.
    initial = fixed+fee*needed*(1/upper-1)
    slope = cost*log_two-fee*needed/(depth*upper)
    curvature = cost*log_two**2
    loss = max(arb(0), -slope)**2/(2*curvature)
    floor = initial-loss
    saving = 100*(1-floor/(arb(str(budget))+arb("1e-8")))
    print("Uniform fixed, fee, slope, relaxation loss, budget floor, saving ceiling %",
          *(v.str(14) for v in (fixed, fee, slope, loss, floor, saving)))


def compare(index):
    with redirect_stdout(None):
        bill, groups, inputs, screen, offer = archive(index)
    counts, widths, rates = inputs
    control = PLANS[2+index]
    offset = ("-.5", "-.25")[index]
    ref = extra.OLD[index]
    original, slow = plan_at(ref, bill, groups, inputs, control.jobs, offset, offer)
    budget = price(original, slow, screen, 4)
    assert round(original.score, 18) == D(control.score)
    assert abs(budget-D(control.years)) < D("1e-9")
    assert (original.retries, slow, original.high) == (control.retries, control.slow, control.blocks)
    print("Density, original jobs, score, years", ref.density, original.jobs,
          round(original.score, 18), round(budget, 9))
    assert (extra.START+extra.LENGTH)*A == START
    seconds = (screen-final.DAY)*shared.YEAR/extra.LENGTH
    setup = D(".349272920")/(64*extra.replay.WIDTH)
    assert 0 < setup < seconds
    print("Matched ns per position, setup component", round(seconds*10**9, 9),
          round(setup*10**9, 9))
    ceiling(original, budget, screen, seconds, widths[0])

    for bits in DEPTHS:
        low, high = log_bounds(bits)
        lift = floor_factor(low)
        survival = floor_factor(-high)
        adjusted = replace(ref, density=ref.density*lift)
        assert final.campaign.budget.models.prime_rate(adjusted.density)*D(".13").exp() < 1
        revised = [(r*survival).quantize(D("1e-10"), rounding=ROUND_FLOOR) for r in rates]
        assert revised == sorted(revised) and len(revised) == 256
        supply = counts[-1]*revised[-1]

        def plan(jobs):
            return plan_at(adjusted, bill, groups, (counts, widths, revised), jobs, offset, offer)

        # Test the crossing and its neighbor. Discrete retries can affect nearby scores.
        left, right = 1_380_000, min(original.jobs, int(supply)-2000)
        assert plan(left)[0].score < original.score <= plan(right)[0].score
        while right-left > 1:
            mid = (left+right)//2
            if plan(mid)[0].score >= original.score:
                right = mid
            else:
                left = mid
        previous, _ = plan(left)
        current, slow = plan(right)
        assert previous.score < original.score <= current.score
        retained = price(current, slow, screen, 4)
        positions = ((1 << bits)-START)//A
        assert positions % (64*extra.replay.WIDTH) == 0
        added = final.DAY+seconds*positions/shared.YEAR
        total = retained+added
        allowance = budget-retained-final.DAY
        assert allowance > 0
        print("Depth, log bounds, mean floor, added positions", bits, low.str(16),
              high.str(16), supply, positions)
        print("Jobs, retries, slow, width, scores", right, current.retries, slow, current.width,
              round(previous.score, 18), round(current.score, 18))
        print("Retained, added, setup only, total years, saving %, speedup",
              *(round(v, 8) for v in (retained, added, setup*positions/shared.YEAR,
                                      total, 100*(1-total/budget), budget/total)))
        for percent in (0, 1, 5):
            available = allowance-budget*percent/100
            if available > 0:
                limit = available*shared.YEAR/positions
                print("Goal %, variable years, ns per position, required speedup",
                      percent, round(available, 6), round(limit*10**9, 9), round(seconds/limit, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable campaign checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        kernel(arb(36)/100_000, A)
        for index in (0, 1):
            compare(index)
