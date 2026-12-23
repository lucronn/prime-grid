"""Apply uniform prime-rate changes to the original wider serial search tariff."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext

from flint import ctx

from gfn_wave_late_signs import fifth, final, noise, refine, summed
from gfn_wave_fifth import extra, shared


def archive_panel():
    """Replay the shared hardware receipts and the width inventory once."""
    band, upper = extra.certificate()
    matched, adverse, _ = extra.tariff()
    counts, widths, _, revised = extra.panel(upper)
    assert counts[-1] == 3_129_803 and counts[-1]*revised[-1] > D("1673666.78")
    bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    fifth.dispatch.geometry()
    groups = [final.limits(n) for n in extra.OLD_VAL]
    return bill, groups, (counts, widths, revised), matched, adverse, band


def sign_offer(index, band):
    old = fifth.continuation(fifth.WIDE_CAPS[index], band, True, 16)
    point = index+2
    intercept, slope = summed.coefficients(summed.POINTS[point], summed.pair_bound())
    new = replace(old, intercept=intercept, slope=slope)
    prior = noise.refine(point, summed.Combined(old, new))[2]
    return refine(point, prior)[2]


def archive(index=0):
    """Use the same sign evidence and offer for all rate scenarios."""
    bill, groups, inputs, matched, _, band = archive_panel()
    return bill, groups, inputs, matched, sign_offer(index, band)


def study():
    with redirect_stdout(None):
        bill, groups, inputs, screen, offer = archive()

    def plan(rho, jobs):
        ref = replace(extra.OLD[0], density=rho)
        return fifth.plan_at(ref, bill, groups, inputs, jobs, "-.5", offer)

    baseline, slow = plan(D(1), 1_562_424)
    target = baseline.score
    original = fifth.price(baseline, slow, screen, 4)
    assert round(target, 18) == D(".500088362461610258")
    assert round(original, 6) == D("112623.480312")
    for rho in map(D, (".95", ".99", "1", "1.05")):
        low, high = 1_450_000, 1_665_000
        assert plan(rho, low)[0].score < target <= plan(rho, high)[0].score
        while high-low > 1:
            mid = (low+high)//2
            if plan(rho, mid)[0].score >= target:
                high = mid
            else:
                low = mid
        before = plan(rho, low)[0]
        current, slow = plan(rho, high)
        assert before.score < target <= current.score
        years = fifth.price(current, slow, screen, 4)
        print("Density, jobs, retries, slow, score on either side", rho, high, current.retries,
              slow, round(before.score, 15), round(current.score, 15))
        print("T4-years, savings %, speedup", round(years, 6), round(100*(1-years/original), 6),
              round(original/years, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable campaign assertions")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        study()
