"""Audit one activation and one permanent stop on the serial GFN retry schedule."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import product
from math import ceil

from flint import arb, ctx

import gfn_wave_bisect_price as price
from gfn_wave_retry_trigger import EXCLUDED, LOW, PER_JOB, prices

YEAR = price.YEAR
TRIGGER = LOW+1
UNSPLIT = LOW+PER_JOB
EARLIEST = ceil(Fraction(TRIGGER, PER_JOB))
LIMIT = 45*YEAR

# Ordinary scaled verifier from gfn_skip_scale_checkpoint.prices, in seconds.
SETUP = D(37*price.SQUARE+30*price.PRODUCT+7*price.CONVERT+6*price.COMPARE)/price.SECOND
SPAN_FEE = D(7*price.PRODUCT)/price.SECOND
END_FEE = D(3*price.PRODUCT)/price.SECOND
JOB = SETUP+318*SPAN_FEE+END_FEE
RETRY = price.PREMIUM*(SETUP+SPAN_FEE)
_, MINIMUM, MAXIMUM, TERMINAL, RAW_RETRY, CREDIT = prices()
A = MAXIMUM-JOB
FEE = RAW_RETRY-RETRY
DROP = CREDIT-FEE
OVERSHOOT = A+PER_JOB*FEE
FLOOR = 4625+price.PREMIUM*price.SPAN*price.FAST
MAX_LOSSES = 1_000


def extra(jobs, grants):
    return A*jobs+FEE*grants-CREDIT*max(0, grants-EXCLUDED)


def control_prices():
    """Rebuild the two full-cap serial controls and challenge the missing-grant slope."""
    from gfn_wave_fifth import exact, extra as screen, shared

    assert exact.REFERENCE[0] == 1000*Fraction(price.FAST)
    with redirect_stdout(None):
        fees = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
        screening, _, _ = screen.tariff()
    widths = (818_966_386_014, 822_182_666_407)
    for case, ref, width in zip(price.PLANS[2:], screen.OLD, widths, strict=True):
        campaign = shared.Campaign(ref.density, case.jobs, case.jobs, case.retries,
                                   D(case.score), width, 3*case.jobs, case.blocks, fees)

        def price_at(used):
            reduced = replace(campaign, retries=used)
            bills = exact.envelopes(reduced, min(used, case.slow))
            return exact.years(bills, exact.REFERENCE)*YEAR

        cap = case.retries
        full = price_at(cap)
        fast = full-price_at(cap-1)
        assert fast >= Fraction(FLOOR) > Fraction(DROP)
        for used in (0, 1, case.slow-1, case.slow, case.slow+1, cap//2):
            delta = full-price_at(used)
            assert delta >= fast*(cap-used)
            assert (delta == fast*(cap-used)) == (used >= case.slow)
        total = D(full.numerator)/full.denominator/YEAR+screening+4*screen.DAY
        assert round(total, 9) == D(case.years)
        print(case.case, "unscaled years, fast seconds", round(total, 14),
              D(fast.numerator)/fast.denominator)
        yield case, total


def certificate(case, target, limit, alarm):
    """Uniform first-crossing bound. Count 41 overloads under the existing delivery event."""
    required = ceil(Fraction(limit+OVERSHOOT+target)/Fraction(FLOOR))
    first = max(1, ceil(Fraction(limit-FEE*EXCLUDED)/Fraction(A)))
    assert 1 <= first <= case.jobs
    # At t=first this also bounds s <= EXCLUDED. Round neither side toward zero.
    max_grants = arb(str(first*A+CREDIT*EXCLUDED-limit))/arb(str(DROP))
    assert max_grants >= EXCLUDED
    p = 1-(-arb(".00622298")).exp()+alarm
    assert 318*p*arb(str(DROP)) > arb(str(A))
    slots = 318*(case.jobs-first)+case.retries
    needed = case.retries-required+1-UNSPLIT-price.CONTAMINATED-max_grants
    bound = price.bernstein(slots, needed, p) if needed > slots*p else arb(1)
    return bound, first, required, max_grants, needed-slots*p


def check_risk(case, target, margins):
    """Reserve the first-prime loss, dispatch, lost-ticket and stopping tails."""
    scenarios = [(alarm, values) for alarm, plan, values in margins if plan == case]
    assert len(scenarios) == 2
    for alarm, headroom in scenarios:
        loss = arb("1.5e-10") if alarm < arb("1e-10") else arb("7e-16")
        lost = price.bernstein(510_000_000, MAX_LOSSES+1, loss)
        assert lost < arb("1e-100")
        assert max(100_000, 20_000+30_000)+16*41+MAX_LOSSES+1 <= price.EXCEPTIONS
        assert 318*case.jobs+case.retries <= 510_000_000
        bound, first, required, upper, gap = certificate(case, target, LIMIT, alarm)
        assert bound+lost < arb("1e-25")
        debit = 320*loss+arb("1.1e-22")+arb("1e-25")
        assert len(headroom) == 13 and all(value > debit for value in headroom)
        least = next(y for y in range(46)
                     if certificate(case, target, y*YEAR, alarm)[0]+lost < arb("1e-25"))
        assert least > 0
        before = certificate(case, target, (least-1)*YEAR, alarm)[0]
        after = certificate(case, target, least*YEAR, alarm)[0]
        assert before+lost > arb("1e-25")
        print("Alarm, first possible split-job count at stop, missing needed, grants bound, gap, tail, headroom",
              alarm.str(8), first, required, upper.str(12), gap.str(12),
              bound.str(7), (headroom[0]-debit).str(9))
        print("Smallest whole-year certificate, previous and passing bounds",
              least, before.str(8), after.str(8))


def histories(jobs, cap):
    """Check both adversarial suffixes at physical job boundaries."""
    # One ordinary rejection on each of the first TRIGGER jobs and none thereafter.
    stopped = ceil(LIMIT/Fraction(A))
    assert stopped+TRIGGER <= jobs
    assert extra(stopped-1, 0) < LIMIT <= extra(stopped, 0) <= LIMIT+OVERSHOOT
    assert (MINIMUM-JOB)*stopped > 0
    print("Quiet suffix jobs, loss range, permanent minimum, all years", stopped,
          *(round(x/YEAR, 9) for x in ((MINIMUM-JOB)*stopped, A*stopped,
                                       (MINIMUM-JOB)*(jobs-TRIGGER))))
    # Five distinct ordinary grants per job until cap, then none. G is affine between knots.
    first = ceil(Fraction(TRIGGER, 5))
    skipped = 5*first
    last, rest = divmod(cap, 5)
    peak = first+EXCLUDED//5
    assert skipped-5 < TRIGGER <= skipped <= UNSPLIT
    assert EXCLUDED % 5 == 0 and first < peak < last < jobs-max(price.GAPS)
    knots = (first, first+1, peak-1, peak, peak+1, last, last+bool(rest), jobs)
    charges = [extra(k-first, min(5*k, cap)-skipped) for k in knots]
    assert max(charges) == charges[3] < LIMIT and charges[-1] < 0
    print("Front-loaded grants, first unsplit jobs, peak debit, final saving, years",
          cap, first, round(max(charges)/YEAR, 9), round(-charges[-1]/YEAR, 9))


def audit(case, old, margins):
    jobs, cap = case.jobs, case.retries
    scaled_fee = jobs*JOB+cap*RETRY+TERMINAL
    adjusted = old+scaled_fee/YEAR
    # At least EARLIEST jobs completed before activation. Maximize t and minimize s.
    target = -extra(jobs-EARLIEST, cap-UNSPLIT)
    prior_target = (cap-UNSPLIT-EXCLUDED)*CREDIT-(cap-UNSPLIT)*RAW_RETRY-jobs*MAXIMUM-TERMINAL
    assert target-scaled_fee > prior_target > 0
    for gap in price.GAPS:
        prefix = jobs-gap
        assert prefix > TRIGGER
        for used in (0, LOW, TRIGGER, UNSPLIT, UNSPLIT+EXCLUDED, cap//2, cap):
            upper = A*(prefix-EARLIEST)+FEE*EXCLUDED-DROP*max(0, used-UNSPLIT-EXCLUDED)
            assert upper-FLOOR*(cap-used) <= -target
    print("Scaled fee, control, target saving, cost, %, speedup, vs legacy, prior guarantee",
          *(round(x, 9) for x in (scaled_fee/YEAR, adjusted, target/YEAR, adjusted-target/YEAR,
                                 100*target/(adjusted*YEAR), adjusted/(adjusted-target/YEAR),
                                 (target-scaled_fee)/YEAR, prior_target/YEAR)))
    histories(jobs, cap)
    check_risk(case, target, margins)
    return adjusted-target/YEAR


def small():
    """Exhaust every prefix through eight toy jobs, including activation and permanent stop."""
    trigger, cap, per_job, excluded, limit = 3, 12, 3, 2, 10
    job, fee, credit = 4, 1, 8
    reached = crossed = prefixes = 0
    for size in range(1, 9):
        for grants in product(range(per_job+1), repeat=size):
            if sum(grants) > cap:
                continue
            used = split = active = bill = 0
            stopped = False
            for count in grants:
                if used >= trigger and not stopped:
                    active += 1
                    bill += job
                    for _ in range(count):
                        split += 1
                        bill += fee
                        if split > excluded:
                            bill -= credit
                    stopped = bill >= limit
                used += count
            assert bill == job*active+fee*split-credit*max(0, split-excluded)
            assert bill <= limit+job+per_job*fee
            if stopped:
                assert active*job+fee*excluded >= limit
                assert split*(credit-fee) <= active*job+credit*excluded-limit
                crossed += 1
            else:
                assert split >= used-(trigger-1+per_job)
            if active:
                assert used >= trigger
                reached += 1
            prefixes += 1
    assert 0 < crossed < reached < prefixes
    print("Toy prefixes, used midpoint, stopped", prefixes, reached, crossed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable price and probability checks")
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        assert TRIGGER == 100_288 and UNSPLIT == 102_513 and EARLIEST == 46
        assert TERMINAL == price.PREMIUM*12_000*END_FEE
        assert 0 < A and 0 < FEE < CREDIT < FLOOR
        print("Job, retry, terminal, incremental job, incremental retry, floor, loss cap years",
              JOB, RETRY, TERMINAL, A, FEE, FLOOR, (LIMIT+OVERSHOOT)/YEAR)
        small()
        with redirect_stdout(None):
            margins = price.risk()
        assert len(margins) == 8
        for case, total in control_prices():
            audit(case, total, margins)
