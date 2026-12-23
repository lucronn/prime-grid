"""Mean price of stopping the funded shift-four schedule at a verified prime."""

from bisect import bisect_right
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import permutations, product
from math import prod

from flint import arb, ctx

import gfn_discovery_oracle_cap as oracle
from gfn_discovery_oracle_cap import MAX_WIDTH, TERMS
from gfn_discovery_survival import (
    DUMMY, SURVIVAL, archive_panel, bounded, extra, fifth, final, grants, shared, sign_offer,
)


WIDTH_LOSS = (146_770_796, 245_365_129)
SHORTAGE = (D("3.236946"), D("3.839532"))
PRESSURE = (D(".000025844687"), D(".000029169100"))
DEBIT = D(".003014370200008")
BAD = D(".004")
ALARM = D("1.8699203787435258e-10")
YEAR = grants.YEAR
MIN_MEAN = 1_100_000
MAX_JOBS = 1_600_000


def controls():
    """Exhaust two complementary supply masks, all first-prime ranks and tariff mixtures."""
    checks = positive = 0
    widths = (8, 7, 4, 2, 1, 0)
    for flags in product((0, 1), repeat=len(widths)):
        for cap in range(1, 6):
            for first in range(1, cap+2):
                credits = 0
                refunds = 0
                shortage = 0
                for mask in (0, 1):
                    paid = [w for w, flag in zip(widths, flags) if flag == mask][:cap]
                    used = min(len(paid), first)
                    delivered = first <= len(paid)
                    credits += sum(delivered and first <= k for k in range(cap))
                    shortage += cap-len(paid)
                    refunds += len(paid)-used
                    fee = sum(3*(50-w)+12+9*(w % 3) for w in paid)
                    part = sum(3*(50-w)+12+9*(w % 3) for w in paid[:used])
                    assert fee-part >= (len(paid)-used)*(3*(50-max(widths))+12)
                assert credits-shortage <= refunds
                positive += int(credits > shortage)
                checks += 1
    # A two-job speculative launch still spends both jobs when the first wins.
    assert sum(1 <= k for k in range(2)) > 2-2
    paths = 0
    for limit in (2, 3, 4):
        expected = [F(0)]*3
        for bits in product((0, 1), repeat=2*limit):
            mass = F(1)
            draws = jobs = grants_used = 0
            closed = False
            for i, bit in enumerate(bits):
                p = F(1+sum(bits[:i]), 4+2*i)
                mass *= p if bit else 1-p
                if closed:
                    continue
                if not i or not bits[i-1]:
                    jobs += 1
                draws += 1
                grants_used += bit
                closed = grants_used == limit or (not bit and (i == 0 or jobs == limit))
            for j, value in enumerate((draws, jobs, grants_used)):
                expected[j] += mass*value
            paths += 1
        trials, starts, issued = expected
        assert trials <= starts+issued and issued <= trials/2
    print("Complementary slates, positive bounds, grant paths", checks, positive, paths)


def reach_controls():
    """Transfer first-hit probability and mean starts using only prefix cdf errors."""
    rates = (F(1, 8), F(1, 4), F(3, 8), F(1, 2))
    cases = 0
    for order in permutations(rates):
        for cap in range(1, len(order)+1):
            rows = order[:cap]
            independent = [prod((1-p for p in rows[:k]), start=F(1)) for k in range(cap+1)]
            # A common uniform latent variable realizes all four nested prime events.
            nested = [1-max(rows[:k], default=F(0)) for k in range(cap+1)]
            hit = sum(p*reach for p, reach in zip(rows, independent[:-1], strict=True))
            assert hit == 1-independent[-1]
            error = max(abs(a-b) for a, b in zip(independent, nested, strict=True))
            assert 1-nested[-1] <= hit+error
            assert abs(sum(independent[:-1])-sum(nested[:-1])) <= cap*error
            cases += 1
    print("Dependent prefix comparisons", cases)


def geometric(cap, beta, slope, success, loss):
    """Sum max(0,success*(1-exp(-slope*(k-beta)))-loss), 0 <= k < cap."""
    root = beta-(1-loss/success).log()/slope
    first = int(root.ceil().unique_fmpz())
    assert 0 < first < cap and first-1 < root < first
    length = cap-first
    miss = (-slope*(first-beta)).exp()*(-slope*length).expm1()/(-slope).expm1()
    return first, length*(success-loss)-success*miss


def recovered(index, panel):
    bill, groups, inputs, screen, _, evidence = panel
    cap, target, archived, width = TERMS[index]
    counts, widths, rates = inputs
    rho = extra.OLD[index].density
    with redirect_stdout(None):
        offer = sign_offer(index, evidence)
    offset = D(("-.25", ".25")[index])
    targets, deficit, missing = shared.allocation(cap, rates, offset, counts, widths)
    assert widths[0] <= MAX_WIDTH and min(widths) >= 0
    assert all(a >= b for a, b in zip(widths, widths[1:]))
    assert final.width(cap, targets, widths) == width
    (retries, slow), rows = final.checkpoints(cap)
    pressure = 1-rows[0][1]
    debit = shared.fixed_debit()+offer.sample_risk+3*fifth.REVIEW
    print("Recomputed width loss, shortage, pressure, debit",
          *(round(v, 20) for v in (deficit, missing, pressure, debit)), flush=True)
    assert deficit <= WIDTH_LOSS[index] and missing <= SHORTAGE[index]
    assert pressure <= PRESSURE[index] and debit <= DEBIT
    assert PRESSURE[index]+DEBIT < BAD
    blocks = final.wave.upper_blocks(cap, groups)
    plan = shared.Campaign(rho, cap, cap, retries, D(target), width, 3*cap, blocks, bill)
    with redirect_stdout(None):
        serial = fifth.price(plan, slow, screen, 7)
        funded = bounded(plan, slow, serial)
    upper = funded.quantize(D(".000001"), rounding="ROUND_CEILING")
    assert round(funded, 6) == D(archived)
    return plan, upper, offer.bands


def expected_refund(index, plan, bands):
    cap = plan.jobs
    masses = [final.MASS_FLOOR, *(item.mass for item in bands)]
    limits = [final.MAX_A, *(item.deficit for item in bands)]
    sizes = (3_600_000, 5_760_000, 5_760_000)
    loss = SURVIVAL*sum(h*s*d for h, s, d in zip(masses, sizes, limits, strict=True))
    assert DUMMY >= sum(masses)/2+D(MAX_WIDTH)/final.HEIGHT
    p = arb("1.781072417990198")*79*arb(str(plan.density))/int(final.HEIGHT)
    assert p*cap*arb(".13").exp() < 1
    lift = arb(str(sum(masses)/2))+arb(plan.width)/(cap*int(final.HEIGHT))
    beta = arb(str(loss))+arb(WIDTH_LOSS[index])/int(final.HEIGHT)
    q = p*lift.exp()
    weight = 1-arb(str(PRESSURE[index]))
    missing = arb(str(SHORTAGE[index]))
    debit = weight*missing*p*arb(str(DUMMY)).exp()+arb(str(DEBIT))
    first, count = geometric(cap, beta, q, weight, debit)
    assert 0 < count-missing < count < cap
    print("Average lift, sign cost, first positive, unstarted retained",
          lift.str(14), loss, first, (count-missing).str(18))
    return count-missing


def primary(plan):
    exact = fifth.exact
    fast, slow = (x/1000 for x in shared.RATES)
    former, tail = fifth.dispatch.verify_fees(plan, (exact.MIXED, exact.PLAIN))
    overhead = plan.bill.overhead-former-2*tail
    assert overhead > 0 and slow > fast > 0
    checks = (exact.MIXED, exact.PLAIN)
    minimum = D(min(check.total for check in checks))/exact.SECOND
    assert (exact.TAIL+fifth.dispatch.checks.BOUNDARY)/D(exact.SECOND) == tail
    fixed = overhead+exact.FULL*minimum+2*tail
    shifted = shared.carry
    steps = shifted.MIXED+shifted.PLAIN-MAX_WIDTH
    assert steps == 332_193_095
    return fixed+steps*fast+shifted.PLAIN*(slow-fast)


def mean_floor(plan, bands, screen, unit, table, total):
    """Identical booked tariff, the calibrated floor law and zero attempt incidents."""
    height = int(final.HEIGHT)
    minimum = arb(str(final.MASS_FLOOR+sum(item.mass for item in bands)))
    assert minimum < total and MIN_MEAN < oracle.MINIMUM < MAX_JOBS <= table.sizes[-1]
    exponent = total/2+(arb(oracle.MINIMUM)/MIN_MEAN-1)*(total-minimum)/2+arb("1e-12")
    slope = arb("1.781072417990198")*79*arb(str(plan.density))*exponent.exp()/height
    epsilon = arb(256)/((1 << 55)-1)
    fixed = plan.bill.fixed/YEAR+plan.bill.screen+screen+11*final.DAY
    weight = 1-arb(".000012852088016069")
    assert oracle.widths.pressure_floor() > D(".000012852088016069")
    gross = (arb(str(plan.score))+arb(str(final.RECOVERY.RESIDUAL)))/weight

    def bound(k):
        width = arb(str(table.at(k)[0]))
        return slope*(k+width/(height-MAX_WIDTH))+epsilon

    print("Transfer exponent, fixed years, gross target",
          exponent.str(18), round(fixed, 14), gross.str(18))
    for target in (arb(".5"), gross):
        low, high = MIN_MEAN, MAX_JOBS
        while high-low > 1:
            mid = (low+high)//2
            if bound(mid) < target:
                low = mid
            else:
                high = mid
        assert bound(low) < target < bound(high)
        # The concave width envelope has right slope at low given by the next cell.
        # Even if a breakpoint lies before high, extending this line is optimistic.
        width = table.widths[bisect_right(table.sizes, low)]
        derivative = slope*(1+arb(str(width))/(height-MAX_WIDTH))
        starts = low+(target-bound(low))/derivative-MAX_JOBS*epsilon
        primary_fee = starts*arb(str(unit))/int(YEAR)
        charged = primary_fee+arb(str(fixed))
        print("Mean bracket and adjacent hit bounds", low, high,
              bound(low).str(15), bound(high).str(15))
        print("Transferred starts, primary, combined floor, rules out 80,000",
              starts.str(20), primary_fee.str(19), charged.str(19), charged > 80_000)


def study(index, panel, table, total):
    plan, funded, bands = recovered(index, panel)
    refund = expected_refund(index, plan, bands)
    cap, retries = plan.jobs, plan.retries
    upper = arb(str(funded))
    fast = arb(str(grants.price.FAST))
    smallest = upper-refund*332_192_433*fast/int(YEAR)
    unit = primary(plan)
    initial = upper-refund*arb(str(unit))/int(YEAR)
    assert initial < smallest < (82_966, 83_785)[index]
    print("Cap, minimum-only ceiling, cost per primary, primary-only ceiling",
          funded, smallest.str(17), unit, initial.str(17))
    p = 1-(-arb(".00622298")).exp()+arb(str(ALARM))
    assert 318*cap+retries <= 510_000_000
    expected = (318*p*(cap-refund)+287+retries*arb(str(BAD)))/(1-p)
    target = -grants.extra(cap-grants.EARLIEST, retries-grants.UNSPLIT)
    restore = target+grants.LIMIT+grants.OVERSHOOT
    assert target > 0 and 0 < expected < retries
    net = ((retries-expected)*arb(str(grants.FLOOR))-arb(str(restore)))/int(YEAR)
    mean = initial-net
    assert 0 < mean < initial
    print("Grants, restored years, net retry discount, mean upper, % below funded, passes",
          expected.str(19), round(restore/YEAR, 12), net.str(16), mean.str(19),
          (100*(1-mean/upper)).str(13), mean < (82_500, 83_350)[index])
    mean_floor(plan, bands, panel[3], unit, table, total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable prefix, tariff and risk checks")
    with ctx.workprec(224), localcontext() as decimal:
        decimal.prec = 60
        controls()
        reach_controls()
        with redirect_stdout(None):
            archive = archive_panel()
            joint = oracle.profile()[1]
            certificate = oracle.certificate()
        for case in (0, 1):
            study(case, archive, joint, certificate)
