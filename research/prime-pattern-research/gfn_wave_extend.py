"""Price the next three eighths of the 84-bit band against the existing wave campaign."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from hashlib import sha256

from flint import arb, ctx

import gfn_quarter_mass as mass
import gfn_wave_quantile as ranks
import gfn_wave_replay as replay
import gfn_wave_shared as shared
import gfn_wave_valuation as valuation
from gfn_quarter_mass import sample
from gfn_sign_pairs import WORST
from gfn_wave_final import DAY, HEIGHT, limits, width
from gfn_wave_prefix_law import OLD
from gfn_wave_slots import OLD_VAL


START = 5 << 57
LENGTH = 3 << 56
SEED = 202612211624
OBSERVED = (43_811, 2_042_778, 871, 5_546_228)
DEBIT = D("1e-8")
GRID = D("1e-14")


def certificate():
    """Bound compatible mass on arbitrary survivor subsets and total mass for supply."""
    assert START == sample.START+sample.LENGTH and START+LENGTH == 13 << 56
    blocks, tail = divmod(LENGTH, sample.PERIOD)
    scale = D(blocks*sample.ALLOWED)/START
    fraction = D(OBSERVED[0])/sample.TRIALS
    lower = mass.kl_endpoint(sample.TRIALS, fraction, False)*scale
    upper = mass.kl_endpoint(sample.TRIALS, fraction, True)*scale+D(tail)/START
    lower = lower.quantize(GRID, rounding=ROUND_FLOOR)
    upper = upper.quantize(GRID, rounding=ROUND_CEILING)
    deficit = mass.sign_bound(OBSERVED).quantize(GRID, rounding=ROUND_CEILING)
    assert mass.RISK*5 < DEBIT and 0 < lower < upper
    assert 0 < deficit < D(".5")

    # Check rejection of each outward endpoint on the wheel-covered support.
    x = arb(OBSERVED[0])/sample.TRIALS
    for value, excluded in ((lower, 0), (upper, tail)):
        y = (arb(str(value))*START-excluded)/(blocks*sample.ALLOWED)
        assert (0 < y < x) if value == lower else (x < y < 1)
        divergence = x*(x/y).log()+(1-x)*((1-x)/(1-y)).log()
        assert sample.TRIALS*divergence > -arb(str(mass.RISK)).log()
    band = shared.ExtraBand(lower, 2*sample.SIZE**2*deficit, DEBIT)
    print("Blocks, tail, point mass, lower, upper, deficit", blocks, tail,
          round(fraction*scale, 15), lower, upper, deficit)
    return band, upper


def tariff():
    """Transfer the matched and adverse ratios only to the incremental raw positions."""
    with redirect_stdout(None):
        runs = [replay.verify(i, replay.receipt(i, key)) for i, key in enumerate(valuation.WAVES)]
    assert all(run.passed for run in runs)
    batches, partial = divmod(LENGTH, 64*replay.WIDTH)
    assert not partial
    for i in range(len(runs)):
        assert all(start+replay.WIDTH <= START for _, start, _ in replay.windows(i))
    base = D("1.25")*LENGTH*WORST/shared.YEAR
    setup = batches*max(run.setup for run in runs)/shared.YEAR
    matched = base*max(run.worst_ratio for run in runs)+setup+DAY
    adverse = base*max(run.adverse_ratio for run in runs)+setup+DAY
    previous = shared.SCREEN-D("58.675")-4*DAY
    assert abs(matched-DAY-previous*LENGTH/(START-(1 << 48))) < D("1e-8")
    print("Batches, core, setup, day, matched, adverse", batches, *(round(x, 12) for x in
          (matched-setup-DAY, setup, DAY, matched, adverse)))
    return matched, adverse, batches


def panel(upper):
    raw = ranks.DATA.read_bytes()
    assert sha256(raw).hexdigest() == "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"
    counts = [n for n, _ in ranks.ranks(ranks.SUBDIVISIONS)]
    widths = [int(HEIGHT)-1-ranks.length(16*int(d)) for d in raw.split()]
    assert tuple(widths[31::32]) == shared.WIDTHS
    with redirect_stdout(None):
        valuation.certify()
        rates = ranks.floors(counts, shared.prefix_floors())
    factor = (-upper).exp()
    revised = [(b*factor).quantize(D("1e-10"), rounding=ROUND_FLOOR) for b in rates]
    assert len(revised) == len(widths) == 256 and revised == sorted(revised)
    for before, after in zip(rates, revised, strict=True):
        assert arb(str(after)) < arb(str(before))*(-arb(str(upper))).exp()
    assert widths[0] < shared.P < shared.carry.MIXED and shared.RATES[1] > shared.RATES[0]
    assert (1+D(34912)/(shared.final.FIRST-1))/4 < shared.final.VARIANCE
    late = D(".101087296434")+D(".008053088075")+upper+D(1)/(2*((1 << 55)-1))
    assert late+widths[0]/HEIGHT < D(".13")
    print("Revised first, last, scaled sum, mean count floor", revised[0], revised[-1],
          int(sum(revised)*10**10), counts[-1]*revised[-1])
    return counts, widths, rates, revised


def study():
    band, upper = certificate()
    matched, adverse, batches = tariff()
    counts, widths, rates, revised = panel(upper)
    with redirect_stdout(None):
        bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    groups = [limits(n) for n in OLD_VAL]
    assert groups == [1571536, 1018496, 564638, 228533, 81762, 23780]
    for ref, offset in zip(OLD, (D("-.5"), D("-.25")), strict=True):
        score, targets, costs, _, _ = shared.score(ref.jobs, rates, ref.density, offset, counts, widths)
        assert score >= ref.required and costs[0] == ref.retries
        assert width(ref.jobs, targets, widths) == ref.width
        assert valuation.upper_blocks(ref.jobs, groups) == ref.blocks
        previous = shared.Campaign(ref.density, ref.jobs, ref.jobs, ref.retries, score,
                                   ref.width, 3*ref.jobs, ref.blocks, bill)
        old = previous.price(*shared.RATES)
        baseline = old.total+4*DAY
        assert abs(baseline-ref.total) < D("1e-8")

        # Center the existing symmetric search on the specified 10,000-job bracket.
        center = replace(ref, jobs=ref.jobs-5000, required=score)
        chosen, below, best, maximizing = shared.crossing(
            center, revised, previous, groups, counts, widths, radius=5000, band=band)
        plan, tick, lost_bits, lost_jobs, slow, _ = chosen
        assert below < score <= plan.score <= best
        assert len(shared.final.checkpoints(plan.jobs)[1]) == 13
        price = plan.price(*shared.RATES)
        assert price.fixed == old.fixed and price.screen == old.screen
        total = price.total+4*DAY+matched
        gross = old.total-price.total
        saved = baseline-total
        print("Density, old cap, cap, jobs avoided, maximizing and selected offsets",
              ref.density, ref.jobs, plan.jobs, ref.jobs-plan.jobs, maximizing, tick)
        print("Target, below, best, chosen", *(round(x, 18) for x in (score, below, best, plan.score)))
        print("Width, blocks, retries, slow, missing bits and jobs", plan.width, plan.high,
              plan.retries, slow, round(lost_bits, 6), round(lost_jobs, 9))
        print("Primary, retries, fixed, prior screen and days, total, gross, saved, %, ratio",
              *(round(x, 12) for x in (price.primary, price.retries, price.fixed, price.screen+4*DAY,
                                       total, gross, saved, 100*saved/baseline, baseline/total)))
        print("Adverse saving, +10% saving, premium %, seconds per batch to break even",
              *(round(x, 10) for x in (gross-adverse, saved-matched/10, 100*saved/matched,
                                       saved*shared.YEAR/batches)))
        print("Matched and adverse gates passed", saved >= 15 and gross > adverse)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all sign, schedule and price checks")
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--sample", action="store_true", help="redraw and check the three fixed streams")
    args = parser.parse_args()
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        if args.sample:
            assert sample.measure_band(START, LENGTH, SEED) == OBSERVED
        study()
