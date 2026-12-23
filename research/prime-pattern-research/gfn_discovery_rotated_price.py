"""Price the earlier fourth-power grid at the current delivery target and rates."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product

from flint import ctx

from gfn_discovery import MIXED, PLAIN
from gfn_discovery_parity_tariff import EARLY, MARGIN
from gfn_discovery_resident_price import WINDOWS, baseline, blocks
from gfn_discovery_survival import (
    OFFSETS, SURVIVAL, archive_panel, extra, fifth, final, grants, score, shared, sign_offer, tangent,
)
import gfn_skip_slope_price as exact


SPAN = exact.SPAN
YEAR_MS = 1000 * exact.YEAR


def schedule(index, panel, target):
    bill, groups, inputs, screen, adverse, band = panel
    counts, widths, rates = inputs
    previous = grants.price.PLANS[index+2]
    offer = sign_offer(index, band)
    control, _ = fifth.plan_at(extra.OLD[index], bill, groups, inputs, previous.jobs,
                               OFFSETS[index], offer)
    assert round(control.score, 18) == D(previous.score)
    model = tangent(index, offer, control.jobs, SURVIVAL, "balanced")
    quota = (1_562_267, 1_578_064)[index]
    ref = shared.Reference(control.density, target, quota, control.retries,
                           control.width, control.high, D(0))
    chosen, below, _, _ = shared.crossing(ref, rates, control, groups, counts, widths,
                                          radius=16, band=model, scorer=score)
    plan, offset, _, missing, slow, _ = chosen
    assert below < target <= plan.score
    serial = fifth.price(plan, slow, screen, 4+model.reviews)
    bills = tuple(exact.envelopes(plan, slow))
    other = F(screen+(4+model.reviews)*final.DAY)
    assert abs(exact.years(bills, exact.REFERENCE)+other-F(serial)) < F(1, 10**39)
    assert counts[-1] == 3_129_803 and counts[-1]*rates[-1] > D("1673666.78") > plan.jobs
    return plan, below, offset, missing, bills, slow, other, serial


def overhead(plan):
    """Add the parity integration reserves and allow a fresh scaled verifier."""
    starts = exact.PREMIUM*plan.retries
    spans = 318*plan.jobs+starts
    # At shift <=10 and W < 2^369, every mixed prefix covers 236 whole spans.
    assert 332_192_807-2-369-(10*(1 << 23)-1) >= 236*SPAN
    exits = 236+(318-236)*683+1
    charge = spans*(1367*5+F("160.2131"))
    charge += (1000+F(blocks.SETUP_MS))*(plan.jobs+starts)
    charge += 2*(exits*plan.jobs+683*starts)
    charge += 1000*F(plan.jobs*grants.JOB+plan.retries*grants.RETRY+grants.TERMINAL)
    return charge/YEAR_MS


def outer_reserves(screen):
    """Cost of a second 25% reserve on late screening time alone for each grid."""
    current = (WINDOWS-EARLY)*D(".086546788")*MARGIN/exact.YEAR
    # Back out the preparation days, early screen and measured batch setup
    # from both parts of the fourth-power tariff. Check against the wave ratio.
    positions = extra.START+extra.LENGTH-(1 << 48)
    batches, remainder = divmod(positions, 64*extra.replay.WIDTH)
    assert remainder == 0
    setup = batches*D(".349272920")/exact.YEAR
    fourth = shared.SCREEN+screen-D("58.675")-5*final.DAY-setup
    ratio = fourth*exact.YEAR/(MARGIN*positions*extra.WORST)
    assert round(ratio, 12) == D(".754174064685")
    return F(current*(MARGIN-1)), F(fourth*(MARGIN-1))


def compare(plan, bills, slow, other, budget, screen, adverse, nominal):
    """One uniform slowdown on all power work including retries. Keep the full serial verifier."""
    # Every primary has 316 initial complete spans, at most one straddling
    # the phase boundary. Use only the smaller saving on 315 spans.
    rate = tuple(map(F, blocks.RATES))
    savings = tuple(((SPAN-1)//n)*n*(s-F(k))
                    for n, s, k in zip((MIXED, PLAIN), rate, blocks.K_RATES, strict=True))
    assert exact.FULL == 316
    credit = (exact.FULL-1)*min(savings)
    assert rate[0] > rate[1] and credit > 0
    # Match the ordering of the serial envelope, including both retry vertices.
    rows = []
    undiscounted = []
    by_phase = []
    vertices = product(exact.vertices(plan), (0, slow))
    for bill, ((jobs, mixed, plain, count), expensive) in zip(bills, vertices, strict=True):
        assert bill.mixed == mixed+SPAN*exact.PREMIUM*(plan.retries-expensive)
        assert bill.plain == plain+SPAN*exact.PREMIUM*expensive
        # A straddling retry can pay the more expensive check and the slower power.
        work = mixed*rate[0]+plain*rate[1]+SPAN*exact.PREMIUM*plan.retries*max(rate)
        fixed = bill.seconds(0, 0, *exact.REFERENCE[2:])/exact.YEAR+other
        undiscounted.append((fixed, work/YEAR_MS))
        rows.append((fixed, (work-credit*jobs)/YEAR_MS))
        # Count includes the possible straddling span. Discard one mixed
        # span per primary, retaining every guaranteed full plain span.
        whole = (count-jobs, exact.FULL*jobs-count)
        assert min(whole)>=0 and sum(whole)==315*jobs
        phase_credit = sum(n*s for n, s in zip(whole, savings, strict=True))
        assert phase_credit>=credit*jobs
        by_phase.append((fixed, (work-phase_credit)/YEAR_MS))
    assert min(work for _, work in rows) > 0
    assert exact.YEAR == 31_557_600
    integration = overhead(plan)
    # Removing the credit changes the power rate on each vertex, including
    # the base to which a slowdown applies. Keep the incumbent bill intact.
    print("Without interval credit, T4-years",
          round(float(integration+max(fixed+work for fixed, work in undiscounted)), 6))
    current_reserve, fourth_reserve = outer_reserves(screen)
    print("Second late screening reserve, current and fourth-power T4-years",
          round(float(current_reserve), 6), round(float(fourth_reserve), 6))
    scenarios = [
        ("integration", integration, budget, rows),
        ("separate full-span credits vs nominal", integration, nominal, by_phase),
        ("one reserve each vs nominal", integration, nominal-current_reserve, by_phase),
        ("two reserves each vs nominal", integration+fourth_reserve, nominal, by_phase),
        ("two reserves each without interval credit vs nominal",
         integration+fourth_reserve, nominal, undiscounted),
        ("adverse extension", integration+F(adverse-screen), budget, rows),
        ("25% extra screen", integration+F(plan.bill.screen+screen)/4, budget, rows),
        ("no interval credit vs nominal", integration, nominal, undiscounted),
    ]
    if plan.density < 1:
        scenarios.append(("yield loss on fourth powers only", integration, nominal, rows))
    for label, surcharge, comparison, prices in scenarios:
        def years(factor):
            return surcharge+max(fixed+work*factor for fixed, work in prices)

        crossover = min((comparison-surcharge-fixed)/work for fixed, work in prices)
        assert years(crossover) == comparison
        print(label, "surcharge, years at transfer, saved %, break-even overhead %, years at +2%",
              *(round(float(x), 6) for x in (surcharge, years(1), 100*(1-years(1)/comparison),
                                            100*(crossover-1), years(F("1.02")))))


def main():
    with redirect_stdout(None):
        panel = archive_panel()
    nominal_case, nominal_bills = baseline(D(1))
    nominal_target = blocks.delivery(nominal_case.jobs, D(1), WINDOWS)[0]
    for index, density in enumerate((D(1), D(".99"))):
        case, reference = baseline(density)
        target, starts = blocks.delivery(case.jobs, density, WINDOWS)
        assert starts == case.starts
        with redirect_stdout(None):
            result = schedule(index, panel, target)
        plan, below, offset, missing, bills, slow, other, serial = result
        assert plan.density == density and below < nominal_target <= plan.score
        print("Density, reference jobs, budget, target", density, case.jobs, round(max(reference), 6),
              round(target, 15))
        print("Fourth-power jobs, retry starts, slow cap, width, blocks, offset, missing",
              plan.jobs, plan.retries, slow, plan.width, plan.high, offset, round(missing, 9))
        print("Below, achieved, old serial years", round(below, 15), round(plan.score, 15),
              round(serial, 6))
        compare(plan, bills, slow, other, F(max(reference)), panel[3], panel[4], F(max(nominal_bills)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable delivery and pricing assertions")
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        main()
