"""Lower prices for an ideal decision at the first temporal sign state."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import accumulate, combinations, product
from math import ceil, floor, isqrt

import gfn_family_four_deferred_price as schedule
import gfn_family_four_even_margin_check as margin
import gfn_family_four_even_order_check as audit


COUNTS = (933_420, 1_044_418, 878_197, 688_626, 345_540, 151_288, 51_864)
STEPS = tuple((2+4*a)*(1 << 21)-4 for a in range(len(COUNTS)))
RATE_MS = 5
P = D("4.54e-7")
HALF = D(".5")
PANEL = 1_545_090
WINDOWS = 405_946_879_917
TERMINAL = D("32.214769")
SHORT_PROOF = 332_192_639
YEAR = audit.YEAR_MS


def capacity(d):
    """Largest integer left open by the exponent-40 one-sided bound."""
    variance = F(21*d, 32)
    jump = F(d, 1 << 18)
    mean = F(11*d, 20)+4500

    def excluded(k):
        x = k-mean
        return x > 0 and x*x >= 80*(variance+jump*x/3)

    lower, upper = 0, d
    assert excluded(upper)
    while lower+1 < upper:
        mid = (lower+upper)//2
        if excluded(mid):
            upper = mid
        else:
            lower = mid
    assert not excluded(lower) and excluded(lower+1)
    # Also compare the first crossing of the completed square after scaling.
    shift = 40*jump/3
    radicand = shift**2+80*variance
    scale = 10**12
    root = F(isqrt(floor(radicand*scale**2)), scale)
    assert root**2 <= radicand < (root+F(1, scale))**2
    assert lower < mean+shift+root <= mean+shift+root+F(1, scale) <= upper
    return lower


def minimum_steps(n, caps, steps=STEPS):
    """Pay the first layer on all n, then each extra layer on unavoidable rows."""
    assert 0 <= n <= caps[-1] and len(steps) == len(caps)
    total = n*steps[0]
    for i in range(1, len(steps)):
        total += max(0, n-caps[i-1])*(steps[i]-steps[i-1])
    return total


def controls():
    checks = 0
    for sizes in product(range(4), repeat=3):
        levels = (2, 7, 11)
        caps = list(accumulate(sizes))
        costs = [cost for cost, count in zip(levels, sizes, strict=True) for _ in range(count)]
        for n in range(len(costs)+1):
            assert minimum_steps(n, caps, levels) == min(sum(group) for group in combinations(costs, n))
            if n:
                # A proved success pays a whole proof and reuses its own prefix.
                cheapest = min(sum(group)-max(group)+17 for group in combinations(costs, n))
                assert cheapest == minimum_steps(n-1, caps, levels)+17
            checks += 1
    print("Exhaustive layer and successful-subset controls", checks)


def success(n, rate=P):
    return 1-(1-rate)**n


def costs():
    assert sum(COUNTS) == 4_093_353 and STEPS[-1] < SHORT_PROOF
    assert (WINDOWS-1)**16 < 1 << (1353-46*16) <= WINDOWS**16
    bits = 46+D(WINDOWS).ln()/D(2).ln()
    shortest = D("1.781072417990198")*bits/332_193_014
    assert shortest < P
    caps = [capacity(d) for d in accumulate(COUNTS)]
    risk = D("1.877e-15")+len(caps)*D(-40).exp()
    print("Upper shortest rate before sign debit, cumulative caps, risk",
          float(shortest), caps, float(risk))
    assert risk < D("2e-15")
    needed = ceil(HALF.ln()/(1-P).ln())
    assert success(needed-1)+risk < HALF <= success(needed)
    print("Exposures, adjacent gross probabilities", needed,
          float(success(needed-1)), float(success(needed)))
    replay = 8225+D("1.10")*(333_190_935*D(".006885231")+27_420_482*D(".012741798")+3*TERMINAL)
    assert replay == D("2916162.38575408310")
    winning_ms = SHORT_PROOF*RATE_MS+(3*TERMINAL+replay)*1000
    print("Winning row and independent replay days", float(winning_ms/86_400_000))
    for n in (needed, PANEL):
        allocated = [min(n, cap)-min(n, prior) for prior, cap in zip([0]+caps[:-1], caps, strict=True)]
        gross = minimum_steps(n, caps)
        assert sum(a*b for a, b in zip(allocated, STEPS, strict=True)) == gross
        verified = minimum_steps(n-1, caps)*RATE_MS+winning_ms
        print("Exposures, allocation, gross steps, gross and verified GPU-years",
              n, allocated, gross, gross*RATE_MS/YEAR, float(verified/YEAR))
    gross_count = YEAR//(STEPS[0]*RATE_MS)
    proved_count = 1+floor((YEAR-winning_ms)/(STEPS[0]*RATE_MS))
    assert 1 < proved_count < gross_count < caps[0]
    assert minimum_steps(proved_count-1, caps)*RATE_MS+winning_ms <= YEAR
    assert minimum_steps(proved_count, caps)*RATE_MS+winning_ms > YEAR
    for n in (gross_count, proved_count):
        required = 1-(HALF.ln()/n).exp()
        print("One-year exposure count, upper chance, required prior and enrichment",
              n, float(success(n)), float(required), float(required/P))
    price = (YEAR-winning_ms)/(needed-1)
    print("Necessary average rejected milliseconds, 5ms steps, cheapest-prefix speedup",
          float(price), float(price/RATE_MS), float(STEPS[0]*RATE_MS/price))
    assert success(needed-1) < HALF and needed <= caps[-1]
    # Every label has marginal P, but with at most one winner the binary history
    # raises the conditional discovery rate after each miss.
    population = 1_200_000
    dependent = ceil(HALF/P)
    assert (dependent-1)*P < HALF <= dependent*P <= population*P <= 1
    assert dependent < needed and success(dependent) < HALF
    print("Single-winner counterexample, tests and probability any winner", dependent, population*P)
    return caps


def recall():
    """Keep the 13-step delivery weights and give every row the favorable rate."""
    grants, risks = audit.risks(PANEL)
    gaps = audit.recovery.MASS.gaps
    assert grants == 3_078_064 and len(risks) == len(gaps) == 13
    assert gaps[0] == 0 and max(gaps) < PANEL
    debit = D(".0030142203")+D(256)/((WINDOWS << 22)-1)
    fill = 1-D(10)/PANEL

    def score(retention):
        total = previous = D(0)
        rate = P*retention
        for gap, risk in reversed(list(zip(gaps, risks, strict=True))):
            current = fill*success(PANEL-gap, rate)
            assert current >= previous
            total += (current-previous)*(1-risk)
            previous = current
        return total-debit

    gross = (1-(HALF.ln()/PANEL).exp())/P
    assert score(gross) < audit.TARGET <= score(D(1))
    lo, hi = 0, 10**12
    while hi-lo > 1:
        mid = (lo+hi)//2
        if score(D(mid)/10**12) >= audit.TARGET:
            hi = mid
        else:
            lo = mid
    lower, upper = D(lo)/10**12, D(hi)/10**12
    assert score(lower) < audit.TARGET <= score(upper)
    # Reconstruct the homogeneous crossing using the archived summation by parts.
    low, high = margin.threshold(WINDOWS, PANEL, 10)
    base = D("1.781072417990198")*(46+D(WINDOWS).ln()/D(2).ln())/333_192_839
    assert lower < low*base/P < high*base/P < upper
    print("Gross recall, delivery brackets, adjacent scores, perfect score",
          float(gross), lower, upper, float(score(lower)), float(score(upper)), float(score(D(1))))


def protected(caps):
    """Price the ideal main work with the original nonprimary reserves."""
    price = schedule.price
    with redirect_stdout(None):
        _, screen = schedule.replay(0)["stratified"]
        _, setup, interval = price.warm.clocks(price.warm.TRIAL.read_text())
    decimal = price.pilot.decimal
    late, batches = screen.charges(WINDOWS)
    retries = F(21, 20)*margin.retry_count(PANEL)
    warm = setup*(PANEL+retries)+interval*(318*PANEL+retries)
    # All terminal copies and independent replays are already in fees.
    steps = minimum_steps(PANEL-1, caps)+SHORT_PROOF
    seconds = ceil(F(steps*RATE_MS, 1000))
    fixed = margin.quote(WINDOWS, D(0), decimal(price.STATIC), lambda _: 0)(PANEL)
    main = margin.quote(WINDOWS, D(0), decimal(price.STATIC), lambda _: seconds)(PANEL)
    assert main-fixed == 1000*seconds
    total = main+decimal(late+batches+warm)
    print("Reserved main, fixed and per-job fees, late, batches, warm and total years",
          float((main-fixed)/YEAR), float(fixed/YEAR), float(decimal(late)/YEAR),
          float(decimal(batches)/YEAR), float(decimal(warm)/YEAR), float(total/YEAR))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable numeric checks")
    with localcontext(prec=70):
        controls()
        caps = costs()
        recall()
        protected(caps)
