"""Price sustained 1,584-step column trials on the adopted 82.6875-bit plan.

The price gate is conditional on the K/S timing, native and arithmetic gates.
It awards no campaign credit. Run without arguments for offline price checks,
or use --replay to reconstruct the frozen 42-bit workload and screen receipts.
"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext

from gfn_checks import SPAN
from gfn_discovery import MIXED
from gfn_discovery_boundary_receipt import IMPORT
from gfn_discovery_direct_budget import DRAW, EXPORT, PREMIUM
from gfn_discovery_fingerprint_depth import EARLY, MARGIN, YEAR, blocks, prefix
from gfn_discovery_signed_middle_price import matched


WINDOWS = 442_688_211_600
SCREEN_SECONDS = D(".070374079")
BATCH_SECONDS = D(".353919623")
K = blocks.K_RATES[0]
ELIGIBLE = 298*((SPAN-1)//MIXED)*MIXED


@dataclass(frozen=True)
class Plan:
    jobs: int
    grants: int
    rank: int
    repeated: int
    distinct: int
    score: D
    historical: tuple[D, D]


# Repeated and distinct sums of integer price keys from the 42-bit inventory.
# Check both branches since a larger restart or redraw fee can switch the maximum.
PLANS = {
    D(1): Plan(1_582_313, 3_152_037, 3_418_894,
               2_936_479_028_753_713_444_352_373, 2_886_185_164_422_078_216_563_373,
               D(".500089126765061"), (D("95357.171823"), D("95411.991247"))),
    D(".99"): Plan(1_598_296, 3_183_799, 3_448_738,
                   2_992_841_742_150_981_686_548_440, 2_938_802_000_765_028_695_993_832,
                   D(".500089041614109"), (D("96302.884601"), D("96358.155142"))),
    D(".95"): Plan(1_665_597, 3_317_542, 3_591_155,
                   3_250_862_162_354_455_665_860_553, 3_178_440_426_843_126_975_850_473,
                   D(".500089191181393"), (D("100285.734759"), D("100342.822184"))),
}


def screening():
    # Two sampling days and one late preparation day. Sorting is in blocks.bill.
    late = WINDOWS-EARLY
    batches = (late+63)//64
    assert EARLY == 67_108_864 and batches == 6_915_954_731
    assert SCREEN_SECONDS*MARGIN**2 == D(".1099594984375")
    return (late*SCREEN_SECONDS*MARGIN**2+batches*BATCH_SECONDS+3*86400)/YEAR


def baseline(density):
    plan = PLANS[density]
    case = blocks.depth.budget(density, plan.jobs, plan.grants, EARLY, prefix.FEES)
    work = tuple(blocks.amount(total, plan.jobs) for total in (plan.repeated, plan.distinct))
    fixed = screening()
    historical = tuple(cost+fixed for cost in blocks.bill(case, work, prefix.STEPS, extra=True))
    assert tuple(round(v, 6) for v in historical) == plan.historical
    return case, historical


def boundary_ms(case, setup, peaks, reserve):
    """Independent all-in setup, export, import and redraw cost for one fee branch."""
    publish, restore, redraw = peaks
    retries = PREMIUM*case.starts
    spans = 318*case.jobs + retries
    fee = 684*max(reserve, publish-EXPORT) + 683*max(reserve, redraw-DRAW)
    return (case.jobs+retries)*setup + spans*(fee+max(IMPORT, restore))


def direct_bills(case, rate, setup, peaks):
    """Add each charge in ms without applying a discount to a prior bill."""
    plan = PLANS[case.density]
    jobs = case.jobs
    retries = PREMIUM*case.starts
    initial, retry, fixed = prefix.FEES
    # Three search preparation days and one for sorting. screening() adds the
    # two samples and late-window preparation separately.
    fees = 1000*(jobs*initial + case.starts*retry + fixed + 4*86400)
    fees += (screening() + MARGIN*case.screen)*blocks.rates.YEAR_MS
    integration = 1000*(jobs+retries) + 2*(13959*jobs+683*retries)
    mixed, plain = blocks.RATES
    plain_steps = prefix.STEPS[1]
    primary = mixed*(blocks.ORIGIN-ELIGIBLE) + rate*ELIGIBLE
    primary += (blocks.K_RATES[1]-plain)*plain_steps
    subtotal = fees + primary*jobs + retries*SPAN*max(mixed, plain)
    pilot = subtotal + D(plan.repeated)/blocks.KEY_SCALE + boundary_ms(case, setup, peaks, 1)
    full = subtotal + D(plan.distinct)/blocks.KEY_SCALE + boundary_ms(case, setup, peaks, 5)
    return pilot/blocks.rates.YEAR_MS, (full+integration)/blocks.rates.YEAR_MS


def estimates(density, rate, setup, peaks):
    """Return historical K, matched K, projected S and T4-years per ms/step."""
    with localcontext() as context:
        context.prec = 60
        case, historical = baseline(density)
        control = matched(case, historical, setup, peaks)
        assert all(after >= before for before, after in zip(historical, control, strict=True))
        # Every primary gets the same discount. Retrying one span still costs the
        # slower original phase, and the sort order and plain suffixes stay fixed.
        slope = D(case.jobs*ELIGIBLE)/blocks.rates.YEAR_MS
        proposal = tuple(cost+slope*(rate-K) for cost in control)
        direct = direct_bills(case, rate, setup, peaks)
        assert all(abs(a-b) < D("1e-46") for a, b in zip(proposal, direct, strict=True))
        return max(historical), max(control), max(proposal), slope


def validate(worst, peak, setup, peaks):
    if not isinstance(peaks, tuple) or len(peaks) != 3:
        raise ValueError("Expected publication, restoration and generation plus refresh times")
    if any(not isinstance(x, D) or not x.is_finite() or x <= 0
           for x in (worst, peak, setup, *peaks)):
        raise ValueError("Expected positive finite Decimal ratio and millisecond values")


def evaluate_runs(*samples):
    """Take componentwise worst inputs across independent runs, never pool ratios."""
    if not samples:
        raise ValueError("Expected at least one timing sample")
    for sample in samples:
        if not isinstance(sample, (list, tuple)) or len(sample) != 4:
            raise ValueError("Expected one ratio, absolute time, setup and boundary tuple per run")
        validate(*sample)
    ratios, absolute, setups, boundaries = zip(*samples, strict=True)
    peaks = tuple(map(max, zip(*boundaries, strict=True)))
    return evaluate(max(ratios), max(absolute), max(setups), peaks)


def evaluate(worst, peak, setup, peaks):
    """Return True only for a strict saving against both K bills at every yield.

    worst is the largest grouped S/K ratio on either clock. peak is the slowest
    scored S interval in ms per step. setup and peaks are the slower root setup
    and the publication, restore and redraw maxima across both arms, in ms.
    """
    if not __debug__:
        raise RuntimeError("Enable the campaign checks")
    validate(worst, peak, setup, peaks)
    with localcontext() as context:
        context.prec = 60
        assert ELIGIBLE == prefix.STEPS[0] == 196_978*MIXED == 312_013_152
        ratio_rate = K*worst
        rate = max(peak, ratio_rate)
        setup = max(setup, blocks.SETUP_MS)
        common = tuple(map(max, zip(blocks.PEAKS, peaks, strict=True)))
        print("K, ratio-derived S, absolute S, billed S ms/step", K, ratio_rate, peak, rate)
        print("Common setup, publish, restore, generation plus refresh ms", setup, *common)
        passed = True
        for density, plan in PLANS.items():
            prior, control, total, slope = estimates(density, rate, setup, common)
            better = total < min(prior, control)
            passed &= better
            tie = K-(control-prior)/slope
            print("Yield, primaries, grants, modeled delivery", density, plan.jobs, plan.grants, plan.score)
            print("Historical K, matched K, S, added overhead, saved vs historical and matched years",
                  *(round(t, 6) for t in (prior, control, total, control-prior, prior-total, control-total)))
            print("Savings %, speedup vs historical, tie and 1% target ms, price pass",
                  round(100*(1-total/prior), 6), round(prior/total, 9),
                  round(tie, 9), round(tie-prior/(100*slope), 9), better)
        return passed


def audit(replay=False):
    from flint import ctx
    import gfn_discovery_fingerprint_price as screen

    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        target = blocks.delivery(1_591_069, D(1), screen.depth.WINDOWS)[0]
        ranks = {r for n, _, _ in prefix.quotas().values() for _, r in prefix.limits(n)}
        assert len(ranks) == 22 and prefix.SIZE42 == 3_603_715
        low, high = screen.depth.LOW, screen.depth.HIGH
        assert low < (WINDOWS << 22) <= high
        old = D(41*prefix.upper_count(17_207))/(prefix.DRAWS-1)
        extra = D(high-low)*prefix.upper_count(7_186)/((low-1)*screen.depth.DRAWS)
        assert (-old-extra).exp() > D(".48")
        if replay:
            setup, _, rate, _, _ = screen.receipts()
            assert (setup, rate) == (BATCH_SECONDS, SCREEN_SECONDS)
            screen.depth.supply()
            keys = prefix.inventory()[-1]
        for density, plan in PLANS.items():
            jobs, grants, score = screen.optimum.quota(WINDOWS, target, density)
            assert (jobs, grants, round(score, 15)) == (plan.jobs, plan.grants, plan.score)
            limits = prefix.limits(jobs)
            limits[-1] = (limits[-1][0], plan.rank)
            filled = previous = 0
            for count, rank in limits:
                filled += count
                assert previous < rank <= prefix.SIZE42 and rank in ranks
                assert D(".48")*rank >= filled+50_000
                previous = rank
            assert filled == jobs
            case, costs = baseline(density)
            assert case.repeat == PREMIUM*grants*SPAN
            direct = direct_bills(case, K, blocks.SETUP_MS, blocks.PEAKS)
            assert all(abs(x-y) < D("1e-46") for x, y in zip(costs, direct, strict=True))
            if replay:
                assert blocks.ceilings(keys, limits) == (plan.repeated, plan.distinct)
                actual = screen.exact_plan(keys, ranks, density, WINDOWS, target)
                reference = screen.bill(actual, SCREEN_SECONDS, BATCH_SECONDS)[0]
                assert abs(reference-max(costs)) < D("1e-46")
            print("Yield, quota, grants, rank, K pilot and integration T4-years",
                  density, jobs, grants, plan.rank, *(round(v, 6) for v in costs))


def self_test():
    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        params = blocks.SETUP_MS, blocks.PEAKS
        good = D(".99"), D(5), *params
        assert evaluate(*good)
        assert not evaluate_runs(good, (D(".95"), K, *params))
        assert not evaluate_runs((D("1.01"), D(4), *params), good)
        # At this ratio only the .95 yield pilot branch exceeds the old bill.
        # Combining the ratio and overhead from separate runs must catch it.
        adverse = D(15), D(300), D(32)
        marginal = D(".999196"), D(5), *params
        expensive = D(".99"), D(5), D(200), adverse
        assert evaluate(*marginal) and evaluate(*expensive)
        assert not evaluate_runs(marginal, expensive)
        for density in PLANS:
            case, costs = baseline(density)
            new = matched(case, costs, D(200), adverse)
            saved = case.jobs*ELIGIBLE*K*(1-marginal[0])/blocks.rates.YEAR_MS
            assert new[1]-saved < max(costs)
            assert (new[0]-saved > max(costs)) == (density == D(".95"))
        prior, control, total, slope = estimates(D(1), K-D(".1"), *params)
        assert prior == control and round(prior-total, 6) == D("1564.448712")
        assert round(K-prior/(100*slope), 11) == D("5.32520295909")
        for invalid in (D("NaN"), D("Infinity"), D(0), D(-1), 1.0):
            try:
                evaluate_runs(good, (invalid, D(5), *params))
            except ValueError:
                continue
            raise AssertionError("Accepted invalid timing")
    print("Synthetic ratio, absolute peak, overhead, sensitivity and invalid-input checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the campaign checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true")
    audit(parser.parse_args().replay)
    self_test()
