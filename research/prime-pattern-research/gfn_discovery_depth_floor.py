"""Bound every joint depth and recovery quota at the incumbent S tariffs."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import floor

from flint import arb, ctx

from gfn_discovery_skipped_price import RATES, S_PEAKS, depth, inputs, parity, rates, reprice


TARGETS = {D(1): ".500088714358", D(".99"): ".500088809795", D(".95"): ".500246475601"}
HALF = (depth.FULL+1)//2
EARLY = 1 << 26
YEAR = 31_557_600


def tariffs():
    phases, _, _, schedules = inputs()
    with redirect_stdout(None):
        fees = parity.overheads(phases, D("23.362664"))

    def overhead(n, a, w):
        case = depth.budget(D(1), n, a, w, fees)
        return reprice(case, *rates.fees(case)[1:], S_PEAKS)[0]

    fixed = overhead(0, 0, EARLY)
    job = overhead(1, 0, EARLY)-fixed
    grant = overhead(0, 1, EARLY)-fixed
    window = overhead(0, 0, EARLY+1)-fixed
    unit, multiplier = rates.largest(phases, *RATES)
    assert multiplier==538 and depth.EARLY==EARLY and depth.YEAR==YEAR
    primary = unit/rates.YEAR_MS
    retry = (1 << 20)*parity.PREMIUM*max(RATES)/rates.YEAR_MS
    moment = depth.fourth(26_824_607, 3_630_021_647, 1 << 19)
    for case, previous in schedules:
        n, a = case.jobs, case.starts
        budget = fixed+(job+primary)*n+(grant+retry)*a+window*(HALF-EARLY)
        assert abs(budget-previous)<D("1e-30")
        p = depth.GRID.PROBABILITY*case.density*depth.depth(HALF)
        actual, starts, _ = depth.delivery(n,p,moment,1_740_000,HALF)
        target = D(TARGETS[case.density])
        assert target<=actual<target+D("1e-12") and starts==a
        print("Density, delivered, funded", case.density, round(actual,15), round(previous,9))
    # Use strictly smaller decimal coefficients to bound the published tariff.
    values = (fixed, job, grant, window, primary, retry)
    lower = [str(D(floor(value*10**24)-1)/10**24) for value in values]
    assert all(0 < value-D(low) < D("3e-24") for value,low in zip(values, lower, strict=True))
    print("Lower charges, fixed/job/grant/window/primary/retry", *lower)
    return tuple(map(arb,lower)), schedules


def bound(charges, density, fraction="1", late="1"):
    """Minimum of c + a/b + w 2^(b-44), with b in [70,100]."""
    fixed, job, grant, window, primary, retry = charges
    job += arb(fraction)*primary
    grant += arb(fraction)*retry
    window *= arb(late)
    lam = arb(".00622298")*arb("1.00000002")
    u = 1-(-lam).exp()
    first = 318*lam**3/6*sum(u**i for i in range(8))
    target = arb(TARGETS[density])
    hazard = -(1-(target+arb(".0030142203"))/(1-first)).log()
    # Upper-round the current calibration to relax the required number of jobs.
    coefficient = arb("5.345470278820122e-9")*arb(str(density))
    assert D("5.345470278820122e-9")>depth.GRID.PROBABILITY
    adjusted = job+grant*318*u/(1-u)
    intercept = fixed+grant*286/(1-u)-window*EARLY-adjusted*hazard
    scale = adjusted*hazard/coefficient
    log2 = arb(2).log()

    def value(bits):
        cost = window*((bits-44)*log2).exp()
        slope = cost*log2-scale/bits**2
        return intercept+scale/bits+cost, slope

    low, high = arb(70), arb(100)
    assert value(low)[1]<0 and value(high)[1]>0
    for _ in range(96):
        middle = (low+high)/2
        slope = value(middle)[1]
        if slope<0:
            low = middle
        else:
            assert slope>0
            high = middle
    # A supporting line from the left endpoint bounds the entire minimum.
    cost, slope = value(low)
    minimum = cost+slope*(high-low)
    assert abs(minimum-cost)<arb("1e-45")
    assert window*(2**56-EARLY)>minimum
    # Even give the early screen away if a shallower option is allowed.
    assert value(arb(70))[0]-arb(75)>minimum
    assert depth.SCALE*depth.GRID.EARLY*D("1.25") < 75
    fixed_depth = value(44+arb(HALF).log()/log2)[0]
    return low, minimum, fixed_depth


def main():
    charges, schedules = tariffs()
    for case, price in schedules:
        bits, minimum, current_depth = bound(charges,case.density)
        price = arb(str(price))
        possible = 100*(1-minimum/price)
        assert 0<possible<arb(".02")
        print("Density, bits, floor, maximum years saved, maximum %, fixed-depth maximum years",
              case.density, *(x.str(15) for x in (bits, minimum, price-minimum, possible, price-current_depth)))
    for fraction in ("1", ".5", ".1", ".01", "0"):
        for late in (".5","1","2"):
            bits, minimum, _ = bound(charges,D(1),fraction,late)
            print("Exponent cost, window price, bits, minimum",
                  fraction, late, bits.str(13), minimum.str(15))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable controls")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 65
        main()
