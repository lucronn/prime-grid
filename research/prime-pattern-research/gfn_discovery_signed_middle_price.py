"""Price changes confined to K's guaranteed mixed intervals at the 11W/4 cutoff."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from flint import ctx

import gfn_discovery_height_blocks as blocks
from gfn_discovery_parity_tariff import EARLY, MARGIN, YEAR, window_counts


WINDOWS = dict(window_counts())["11/4"]
STEPS = (312_013_152, 1_048_234)
FEES = (D("51860.75775871159813891905"), D("4708.2392289995"), D("3759658051.256559642"))
# Archived 41-bit workload inputs: jobs, retry grants, repeated and distinct
# height sums, published total. The standalone replay verifies these once.
CASES = {
    D(1): (1_591_069, 3_169_437, 528_896_692_233_466, 528_885_389_587_982, D("95767.681020")),
    D(".99"): (1_607_141, 3_201_376, 534_242_740_603_856, 534_231_025_860_322, D("96719.088862")),
    D(".95"): (1_675_575, 3_337_370, 557_008_474_090_000, 556_994_633_633_612, D("100770.508305")),
}


def baseline(density):
    jobs, grants, repeated, distinct, expected = CASES[density]
    # Keep the early allowance. The direct cached 5,350-key rate replaces
    # the entire transferred late charge, including its old key-count factor.
    case = blocks.depth.budget(density, jobs, grants, EARLY, FEES)
    late = WINDOWS-EARLY
    screen = (late*D(".086546788")*MARGIN**2 + ((late+63)//64)*D(".353919623") + 86400)/YEAR
    work = tuple(blocks.power_ms(height, jobs) for height in (repeated, distinct))
    costs = tuple(screen+c for c in blocks.bill(case, work, STEPS, extra=True))
    assert round(max(costs), 6) == expected
    return case, costs


def matched(case, historical, setup_ms, peaks):
    """Replace the two historical boundary charges before choosing the larger bill."""
    old = blocks.reprice(case, D(0), D(0), blocks.PEAKS)
    new = blocks.reprice(case, D(0), D(0), peaks)
    count = case.jobs+blocks.parity.PREMIUM*case.starts
    setup = count*(setup_ms-blocks.SETUP_MS)/blocks.rates.YEAR_MS
    return tuple(cost+setup+(after-before)
                 for cost, before, after in zip(historical, old, new, strict=True))


def evaluate(ratio, peak_ms, setup_ms, peaks):
    """Return True only for a saving against both baselines at every density.

    Ratio is candidate/K elapsed time. Peak is the candidate's ms per step,
    setup the slower measured root setup in the pair in ms, and peaks are
    maximum publication, restoration and generation plus refresh times in ms.
    """
    if not __debug__:
        raise RuntimeError("Enable the historical price checks")
    if not isinstance(peaks, tuple) or len(peaks) != 3:
        raise ValueError("Expected three boundary peaks")
    if any(not isinstance(x, D) or not x.is_finite() or x <= 0
           for x in (ratio, peak_ms, setup_ms, *peaks)):
        raise ValueError("Expected finite positive Decimal timings and ratio")
    with localcontext() as decimal:
        decimal.prec = 60
        k = blocks.K_RATES[0]
        candidate = max(k*ratio, peak_ms)
        setup = max(setup_ms, blocks.SETUP_MS)
        common = tuple(map(max, zip(blocks.PEAKS, peaks, strict=True)))
        print("K and candidate mixed ms/step, eligible mixed steps", k, candidate, STEPS[0])
        print("Common setup, publish, restore, generation plus refresh ms", setup, *common)
        passed = True
        for density in CASES:
            case, previous = baseline(density)
            control = matched(case, previous, setup, common)
            change = case.jobs*STEPS[0]*(candidate-k)/blocks.rates.YEAR_MS
            proposal = tuple(cost+change for cost in control)
            old, current, total = map(max, (previous, control, proposal))
            assert current >= old
            better = total < min(old, current)
            passed &= better
            print("Density, jobs, retries", density, case.jobs, case.starts)
            print("Historical K, matched K, proposal T4-years (pilot, integration)",
                  *(round(t, 6) for t in (*previous, *control, *proposal)))
            print("Proposal T4-years, additional overhead, saves vs historical and matched K, pass",
                  round(total, 6), round(current-old, 6), round(old-total, 6),
                  round(current-total, 6), better)
        return passed


def replay():
    """Check the fast receipt inputs against the original 41-bit height procedure."""
    with redirect_stdout(None):
        heights = blocks.heights(*blocks.active())[0]
        phases, _, steps, originals = blocks.inputs()
        assert steps == STEPS and blocks.parity.overheads(phases, D("23.362664")) == FEES
        for original, _ in originals:
            density = original.density
            n, grants, repeated, distinct, _ = CASES[density]
            target = blocks.crossing(original, blocks.PRIMARY_WINDOWS)[-1]
            score, starts = blocks.delivery(n, density, WINDOWS)
            assert starts == grants and blocks.delivery(n-1, density, WINDOWS)[0] < target <= score
            assert blocks.ceilings(heights, blocks.blocks(n)) == (repeated, distinct)
    print("Verified mixed coverage, fees, quotas and both height sums at all three densities")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the historical price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        replay()
        print("Synthetic comparisons, no device credit")
        assert evaluate(D(".99"), D(5), blocks.SETUP_MS, blocks.PEAKS)
        with redirect_stdout(None):
            assert not evaluate(D(".99"), blocks.K_RATES[0], blocks.SETUP_MS, blocks.PEAKS)
            assert not evaluate(D("1.01"), D(5), blocks.SETUP_MS, blocks.PEAKS)
            adverse = (D(15), D(300), D(32))
            case, fees = baseline(D(1))
            high = matched(case, fees, D(200), adverse)
            assert fees[0] < fees[1] and high[0] > high[1]
            assert not evaluate(D(".99999"), D(5), D(200), adverse)
        print("Absolute time floor, regression, fee crossover and overhead controls passed")
