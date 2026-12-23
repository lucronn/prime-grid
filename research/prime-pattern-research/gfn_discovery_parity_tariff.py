"""Reprice the 41-bit height blocks with direct 5,350-key screen timings."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, InvalidOperation, localcontext
from fractions import Fraction
from math import ceil

from flint import ctx

import gfn_discovery_height_blocks as blocks
from gfn_discovery_parity_depth import EARLY, YEAR, budget, late_bill


SCALES = ("1", "17/16", "9/8", "5/4", "3/2", "7/4", "2", "9/4", "5/2", "11/4")
CURRENT = {D(1): D("97661.934990"), D(".99"): D("98629.547831"),
           D(".95"): D("102750.178069")}
DEFAULT_RATES = (D(".15"), D(".22"), D(".30"), D(".35"))
MARGIN = D("1.25")
# The existing 41-bit sampler covers k < 5*2^(82-24). Each window
# contributes 2^22 k. Keep the strict cutoff used by blocks.delivery.
MAX_WINDOWS = (5 << 36)-1


def window_counts():
    for label in SCALES:
        windows = ceil(blocks.WINDOWS*Fraction(label))
        assert EARLY < windows <= MAX_WINDOWS
        yield label, windows
    yield "limit", MAX_WINDOWS


@dataclass(frozen=True)
class Plan:
    scale: str
    windows: int
    jobs: int
    grants: int
    score: D
    base: D
    slow: D

    def costs(self, rate, setup, extra_day=False):
        """T4-years in ordinary, high screen, slow arithmetic and combined cases."""
        if not rate.is_finite() or rate <= 0 or not setup.is_finite() or setup < 0:
            raise ValueError("Require a positive finite rate and nonnegative finite setup")
        late = self.windows-EARLY
        batches = (late+63)//64
        fixed = (batches*setup + (86400 if extra_day else 0))/YEAR
        # The rate covers this grid directly. Apply the two established
        # window margins, then stress only the timed work by another 25%.
        screen = late*rate*MARGIN**2/YEAR
        return tuple(base+fixed+screen*factor for base in (self.base, self.slow)
                     for factor in (1, MARGIN))


def schedules():
    """Replay the pinned 41-bit mask and all three matched quota calculations."""
    if not __debug__:
        raise RuntimeError("Enable the inventory, coverage and quota checks")
    with localcontext() as decimal, ctx.workprec(224), redirect_stdout(None):
        decimal.prec = 60
        ordered = blocks.heights(*blocks.active())[0]
        phases, _, steps, originals = blocks.inputs()
        fees = blocks.parity.overheads(phases, D("23.362664"))
        legacy_rate = blocks.depth.GRID.FEE*blocks.depth.SCALE/MARGIN
        result = {}
        for old, _ in originals:
            panel = {}
            # Match the score actually delivered by the latest funded quota,
            # including its rounding surplus above the earlier target.
            target = blocks.crossing(old, blocks.PRIMARY_WINDOWS)[-1]
            for label, windows in window_counts():
                n, grants, previous, _, score = blocks.crossing(old, windows)
                if score < target:
                    n += 1
                    previous = score
                    score, grants = blocks.delivery(n, old.density, windows)
                assert previous < target <= score < blocks.delivery(n+1, old.density, windows)[0]
                limits = blocks.blocks(n)
                assert limits[-1][1] <= blocks.POPULATION
                heights = blocks.ceilings(ordered, limits)
                work = tuple(blocks.power_ms(total, n) for total in heights)
                case = budget(old.density, n, grants, windows, fees)
                normal = max(blocks.bill(case, work, steps, extra=True))
                slow = max(blocks.bill(case, work, steps, extra=True, slowdown=D("1.05")))
                if label == "17/16":
                    assert windows == blocks.PRIMARY_WINDOWS
                    assert round(normal, 6) == CURRENT[old.density]
                # Retain the scaled early allowance, sorting day, proof and
                # recovery. Replace only the transferred late-window charge.
                late = late_bill(windows)
                plan = Plan(label, windows, n, grants, score, normal-late, slow-late)
                assert abs(plan.costs(legacy_rate, D(0))[0]-normal) < D("1e-40")
                panel[label] = plan
            result[old.density] = panel
        assert result.keys() == CURRENT.keys()
        return result


def report(panels, rates, setup, extra_day=False, *, details=False):
    """Keep each ordinary winner fixed when comparing the three stresses."""
    print("Setup seconds per started 64 windows, extra preparation day", setup, extra_day)
    print("Cost order is ordinary, 25% higher window rate, 5% slower powers, both")
    for density, panel in panels.items():
        print("Density, historical 17/16 T4-years", density, CURRENT[density])
        print("Maximum supported windows, jobs, delivered",
              MAX_WINDOWS, panel["limit"].jobs, round(panel["limit"].score, 15))
        winners = []
        for rate in rates:
            costs = {key: plan.costs(rate, setup, extra_day) for key, plan in panel.items()}
            if details:
                print("Raw seconds per 2^22 positions", rate)
                for key, plan in panel.items():
                    print("Scale, windows, jobs, grants, score, costs", key, plan.windows,
                          plan.jobs, plan.grants, round(plan.score, 15),
                          *(round(x, 6) for x in costs[key]))
            best = min(SCALES, key=lambda scale: costs[scale][0])
            plan = panel[best]
            winners.append((plan, costs[best]))
            years = costs[best][0]
            reference = costs["17/16"]
            saved = [x-y for x, y in zip(reference, costs[best], strict=True)]
            print("Rate, best scale, windows, jobs, grants, delivered", rate, best,
                  plan.windows, plan.jobs, plan.grants, round(plan.score, 15))
            print("T4-years", *(round(x, 6) for x in costs[best]))
            print("Savings vs repriced 17/16, all positive",
                  *(round(x, 6) for x in saved), min(saved) > 0)
            print("Vs historical years saved, %, speedup, limit diagnostic years",
                  round(CURRENT[density]-years, 6), round(100*(1-years/CURRENT[density]), 6),
                  round(CURRENT[density]/years, 9), round(costs["limit"][0], 6))
        if len(winners) == 2:
            (proposed, first), (control, second) = winners
            matched = proposed.costs(rates[1], setup, extra_day)
            print("First rate vs second, proposed and control scales", proposed.scale, control.scale)
            for label, reference in (("Both at proposed scale", matched), ("Each at own scale", second)):
                gains = [x-y for x, y in zip(reference, first, strict=True)]
                print(label, "T4-years saved, all positive",
                      *(round(x, 6) for x in gains), min(gains) > 0)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rate", action="append",
                        help="Seconds per 2^22 raw positions excluding setup. "
                             "Pass twice for a proposed vs control comparison.")
    parser.add_argument("--setup", default=".4", help="Setup seconds per 64 late windows")
    parser.add_argument("--extra-day", action="store_true", help="Add one preparation T4-day")
    parser.add_argument("--details", action="store_true", help="Report every depth")
    args = parser.parse_args()
    try:
        rates = tuple(map(D, args.rate)) if args.rate else DEFAULT_RATES
        setup = D(args.setup)
    except InvalidOperation:
        parser.error("Use decimal seconds for rate and setup")
    if any(not rate.is_finite() or rate <= 0 for rate in rates):
        parser.error("Rates must be finite and positive")
    if not setup.is_finite() or setup < 0:
        parser.error("Setup must be finite and nonnegative")
    with localcontext() as decimal:
        decimal.prec = 60
        report(schedules(), rates, setup, args.extra_day, details=args.details)


if __name__ == "__main__":
    main()
