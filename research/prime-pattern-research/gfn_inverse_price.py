"""Compare phase rates on the fixed shift-four, 83-bit GFN search in T4-years."""

from argparse import ArgumentParser, ArgumentTypeError
from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, InvalidOperation, ROUND_FLOOR, localcontext
from functools import cache

import gfn_progression_budget as conditioned
import gfn_progression_gram as gram
import gfn_sign_pairs as paired
import gfn_sign_pool as pool
from gfn_cell_budget import BOUNDARY, MIXED, PLAIN, YEAR, Tariff, budget, carry, prior, tariff
from gfn_progression_price import BANDS, CAP_RISK, plans, screen_prices, survivor_cap
from gfn_shift_four import ENDS, PLAN, valuation_limits


# Milliseconds per step from gfn_grid_trial.md. The rounded plain rate
# is the upper eight-decimal rounding of the four archived trial prices.
ORIGINAL = (1000*MIXED, 1000*PLAIN)
ROUNDED = (D("6.4169822"), D("6.07475039"))
DRAW_MS = D("23.203218")
EXPORT_MS = D("7.853344")
PREMIUM = D("1.05")


@dataclass(frozen=True)
class Cost:
    primary: D
    retries: D
    fixed: D
    screen: D
    phases: D  # Included in primary and retries.

    @property
    def total(self):
        return self.primary+self.retries+self.fixed+self.screen


@dataclass(frozen=True)
class Campaign:
    density: D
    intended: int
    jobs: int
    retries: int
    score: D
    width: int
    low: int
    high: int
    bill: Tariff

    def price(self, mixed_ms, plain_ms, draw_ms=DRAW_MS, export_ms=EXPORT_MS):
        """Price the original quota and all reserves in T4-years."""
        mixed, plain, draw, export = map(D, (mixed_ms, plain_ms, draw_ms, export_ms))
        if not all(x.is_finite() for x in (mixed, plain, draw, export)):
            raise ValueError("all fees must be finite")
        if min(mixed, plain) <= 0 or min(draw, export) < 0:
            raise ValueError("step times must be positive and boundary fees nonnegative")

        # The valuation bound must change sides when plain steps cost more.
        # A retry pays a full span of the slower phase, including the premium.
        blocks = self.low if mixed >= plain else self.high
        moved = carry.L*blocks
        mixed_steps = self.jobs*carry.MIXED-self.width-moved
        plain_steps = self.jobs*carry.PLAIN+moved
        primary = (mixed_steps*mixed+plain_steps*plain)/1000
        retry = PREMIUM*self.retries*carry.SPAN*max(mixed, plain)/1000
        boundary_delta = (683*draw+684*export)/1000-BOUNDARY
        initial = primary+self.jobs*(self.bill.overhead+318*boundary_delta)
        repeats = retry+self.retries*(self.bill.retry+PREMIUM*boundary_delta)
        return Cost(initial/YEAR, repeats/YEAR, self.bill.fixed/YEAR, self.bill.screen,
                    (primary+retry)/YEAR)


@cache
def campaigns():
    """Recompute both protected quotas using the recorded three-stream samples."""
    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        grid = D("1e-12")
        early, survival = gram.bounds(79, gram.OBSERVED[79])
        suffixes, valuations = conditioned.groups(early.quantize(grid, rounding=ROUND_FLOOR), survival)
        mass = pool.trimmed_mass(83)
        cert = paired.certificate(paired.OBSERVED[83])
        widths = [carry.HEIGHT-1-budget.order.length(16*d) for d in ENDS]
        # The width credit grows by at most widths[0] per job. The plain
        # block credit grows by at most 3+len(valuations). Thus charging
        # the full cap bounds every shorter list for any positive rates.
        assert widths[0]+carry.L*(3+len(valuations)) < carry.MIXED
        fees = carry.prices()
        price = paired.WORST*D("1.25")
        screen = screen_prices({bits: price for bits in BANDS})[83]
        bill = replace(tariff(4, fees), screen=screen)
        assert bill.overhead > 318*BOUNDARY and bill.retry > PREMIUM*BOUNDARY
        cases = []
        for density, (_, rows) in plans().items():
            n = rows[0].jobs
            base = prior.phase.build(4, density, fees)
            old, _, _, _, _, fill, gross = budget.cycle(n, density, widths, base.old_price, PLAN)
            assert old == rows[0].score and gram.MIN_LATE <= n <= conditioned.SURVIVORS[-1]
            lower = (1-(-mass/2).exp())*(1-2*paired.POPULATION*cert.shortfall/n)
            jobs, risk = survivor_cap(n, lower.quantize(grid, rounding=ROUND_FLOOR))
            assert risk <= CAP_RISK
            (retries, _), score = conditioned.revised_recovery(n, jobs, density, fill, gross)
            score -= pool.DEBIT-conditioned.DEBIT
            assert score >= budget.FLOOR
            width, low = conditioned.discounts(jobs, widths, suffixes, valuations)
            _, high = valuation_limits(prior.phase.HIST, jobs)
            assert low <= high and high*carry.L+width < jobs*carry.MIXED
            case = Campaign(density, n, jobs, retries, score, width, low, high, bill)
            original = case.price(*ORIGINAL).total
            assert abs(original-bill.total(jobs, retries, width, low, MIXED)) < D("1e-40")
            expected = D("111472.348864") if density == 1 else D("112582.321138")
            assert round(original, 6) == expected
            cases.append(case)
        return tuple(cases)


def compare(original=ORIGINAL, rounded=ROUNDED, modified=None, draw_ms=DRAW_MS, export_ms=EXPORT_MS):
    """Hold draw, export and all non-phase prices common across the proposed rates."""
    print("Common draw and export ms", draw_ms, export_ms)
    rates = {"original": original, "rounded": rounded}
    if modified is not None:
        rates["modified"] = modified
    for case in campaigns():
        print("Density, intended, paid, retries, net score", case.density, case.intended,
              case.jobs, case.retries, round(case.score, 14))
        totals = {}
        for label, (mixed, plain) in rates.items():
            cost = case.price(mixed, plain, draw_ms, export_ms)
            total = totals[label] = cost.total
            print(label, "mixed and plain ms", mixed, plain)
            print("Primary, retries, fixed, screen, total, phase-only T4-years",
                  *(round(x, 6) for x in (cost.primary, cost.retries, cost.fixed,
                                           cost.screen, total, cost.phases)))
            for name, before in totals.items():
                if name != label:
                    print(label, "vs", name, "saved years, %, speed ratio",
                          round(before-total, 6), round(100*(1-total/before), 8), round(before/total, 9))
            if label == "rounded":
                # Scaling both phase prices preserves their order and the rate used on retries.
                print("Rounded phase reduction % to match original and to save 1% overall",
                      *(round(100*(total-target*totals["original"])/cost.phases, 8)
                        for target in (D(1), D(".99"))))


def milliseconds(text):
    try:
        return D(text)
    except InvalidOperation as exc:
        raise ArgumentTypeError("expected a decimal in milliseconds") from exc


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the quota, price and score checks")
    parser = ArgumentParser(description=__doc__)
    for label, default in (("original", ORIGINAL), ("rounded", ROUNDED), ("modified", None)):
        parser.add_argument("--"+label, type=milliseconds, default=default, nargs=2,
                            metavar=("MIXED_MS", "PLAIN_MS"))
    parser.add_argument("--draw-ms", type=milliseconds, default=DRAW_MS)
    parser.add_argument("--export-ms", type=milliseconds, default=EXPORT_MS)
    with localcontext() as context:
        context.prec = 60
        try:
            compare(**vars(parser.parse_args()))
        except ValueError as exc:
            parser.error(str(exc))
