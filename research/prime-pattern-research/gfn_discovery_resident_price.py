"""Price eight-column intervals on the fixed 42-bit prefix policy."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from flint import ctx

from gfn_discovery import MIXED
import gfn_discovery_prefix42 as prefix
from gfn_discovery_signed_middle_price import STEPS, WINDOWS, blocks, matched


# Repeated and distinct sums of phase keys, and the published larger bill.
# Check these against the sorted inventory in replay(), outside receipt handling.
PREFIXES = {
    D(1): (2_963_555_663_291_318_723_421_849, 2_911_712_139_785_572_135_914_993, D("95750.485438")),
    D(".99"): (3_018_132_315_637_553_458_642_809, 2_964_016_611_796_731_815_013_585, D("96701.898831")),
    D(".95"): (3_294_089_666_440_486_386_646_575, 3_214_396_531_654_400_876_631_651, D("100753.859369")),
}


def baseline(density):
    jobs, grants = prefix.CASES[density][:2]
    score, starts = blocks.delivery(jobs, density, WINDOWS)
    assert starts == grants
    repeated, distinct, expected = PREFIXES[density]
    work = tuple(blocks.amount(key, jobs) for key in (repeated, distinct))
    case = blocks.depth.budget(density, jobs, grants, prefix.EARLY, prefix.FEES)
    bills = blocks.bill(case, work, STEPS, extra=True)
    # The published tariff adds the same late screen, setup and sampling
    # charges to both bills. Keep them separate as the maximum can switch.
    total = prefix.costs(density, WINDOWS, jobs, grants, score, work, True)[0]
    assert round(total, 6) == expected
    surcharge = total-max(bills)
    return case, tuple(cost+surcharge for cost in bills)


def evaluate(worst, peak, setup, peaks):
    """Require lower cost than historical and matched K at all three densities.

    Use the least favorable grouped R/K ratio and the slowest observed R
    milliseconds per step. Both arms pay the same adverse setup, publication,
    restoration and redraw allowances. Only full mixed intervals change.
    """
    if not __debug__:
        raise RuntimeError("Enable campaign price checks")
    if not isinstance(peaks, tuple) or len(peaks) != 3:
        raise ValueError("Expected three boundary peaks")
    if any(not isinstance(x, D) or not x.is_finite() or x <= 0
           for x in (worst, peak, setup, *peaks)):
        raise ValueError("Expected finite positive Decimal timings and ratio")

    with localcontext() as decimal:
        decimal.prec = 60
        k = blocks.K_RATES[0]
        resident = max(k*worst, peak)
        setup = max(setup, blocks.SETUP_MS)
        common = tuple(map(max, zip(blocks.PEAKS, peaks, strict=True)))
        assert STEPS[0] == 196_978*MIXED
        print("K and R mixed ms/step, eligible steps per primary", k, resident, STEPS[0])
        print("Common setup, publish, restore, generation plus refresh ms", setup, *common)
        passed = True
        for density in PREFIXES:
            case, historical = baseline(density)
            control = matched(case, historical, setup, common)
            # Equal change per primary preserves the ordering of every prefix.
            delta = case.jobs*STEPS[0]*(resident-k)/blocks.rates.YEAR_MS
            proposal = tuple(cost+delta for cost in control)
            old, current, total = map(max, (historical, control, proposal))
            assert current >= old
            better = total < min(old, current)
            passed &= better
            print("Density, jobs, retry grants", density, case.jobs, case.starts)
            print("Historical K, matched K, R T4-years (pilot, integration)",
                  *(round(t, 6) for t in (*historical, *control, *proposal)))
            print("Extra overhead, saved vs historical and matched K, matched %, speedup, pass",
                  round(current-old, 6), round(old-total, 6), round(current-total, 6),
                  round(100*(1-total/current), 6), round(current/total, 9), better)
        return passed


def replay():
    """Check the archived sums, coverage, fees and quotas without deeper outcomes."""
    with redirect_stdout(None):
        keys = prefix.inventory()[-1]
        phases, _, steps, originals = blocks.inputs()
        assert steps == STEPS and blocks.parity.overheads(phases, D("23.362664")) == prefix.FEES
        assert PREFIXES.keys() == prefix.CASES.keys() == {case.density for case, _ in originals}
        for original, _ in originals:
            density = original.density
            case, historical = baseline(density)
            target = blocks.crossing(original, blocks.PRIMARY_WINDOWS)[-1]
            assert blocks.delivery(case.jobs-1, density, WINDOWS)[0] < target
            assert blocks.delivery(case.jobs, density, WINDOWS)[0] >= target
            sums = blocks.ceilings(keys, prefix.limits(case.jobs))
            assert sums == PREFIXES[density][:2]
            assert max(historical) == historical[1]
    print("Verified 42-bit sums, eligible steps, fees and quotas at all three densities")


def self_test():
    with localcontext() as decimal:
        decimal.prec = 60
        print("Synthetic timings only")
        assert evaluate(D(".99"), D(5), blocks.SETUP_MS, blocks.PEAKS)
        with redirect_stdout(None):
            assert not evaluate(D(".99"), blocks.K_RATES[0], blocks.SETUP_MS, blocks.PEAKS)
            assert not evaluate(D("1.01"), D(5), blocks.SETUP_MS, blocks.PEAKS)
            adverse = (D(15), D(300), D(32))
            # At this ratio only the .95 pilot bill exceeds the historical
            # ceiling. Using just the integration bill would accept the change.
            ratio = D(".999196")
            for density in PREFIXES:
                case, fees = baseline(density)
                high = matched(case, fees, D(200), adverse)
                saving = case.jobs*STEPS[0]*blocks.K_RATES[0]*(1-ratio)/blocks.rates.YEAR_MS
                assert high[1]-saving < fees[1]
                assert (high[0]-saving > fees[1]) == (density == D(".95"))
            assert not evaluate(ratio, D(5), D(200), adverse)
        print("Absolute floor, slowdown, fee crossover and overhead controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable campaign price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        replay()
    self_test()
