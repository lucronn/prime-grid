"""Price hypothetical arithmetic rates for the linked fourth-power trials."""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

from flint import ctx

import gfn_family_four_step_margin as margin
from gfn_fourth_link_cost import BASE


SPACING = {
    "chained": 496_798_001_666,
    "restored": 493_456_648_706,
    "plus_both": 492_295_285_250,
}


def reprice(paths):
    classes, samples, hazard, variance, fees = margin.order.prepare(paths)
    budget, original, slopes = margin.costs(classes, samples, hazard, variance)
    funding = margin.independent(paths)
    limit = margin.primary.LIMIT
    print("Assume each spacing ratio is the elapsed arithmetic ratio.")
    print("Arm, premium %, relative yield, screen, bits, jobs, grants, years, years saved, saving %, speedup")
    for density in (Decimal(1), Decimal(".99")):
        raw = margin.order.plans(density, budget.loss, fees)
        reference = margin.primary.RATIO
        margin.mark.confirm_quotas(funding(reference), budget.loss, margin.decimal(reference), density, raw)
        plans = margin.choices(raw, budget, original, slopes, fees)
        for arm, spacing in SPACING.items():
            ratio = Fraction(spacing, BASE[1])
            assert margin.LOW <= ratio <= margin.HIGH
            funded = funding(ratio)
            for label, screen in margin.SCREENS.items():
                prices = []
                for plan in plans:
                    charge = plan.bill(ratio, screen)
                    quote = margin.check.quote(plan.windows, margin.decimal(screen),
                                               margin.decimal(ratio), funded)
                    assert abs(margin.decimal(charge) - quote(plan.jobs)) < Decimal("1e-25")
                    prices.append((charge, plan))
                cost, best = min(prices, key=lambda row: row[0])
                print(arm, margin.percent(ratio), density, label, best.tick/16, best.jobs,
                      best.grants, margin.annual(cost), margin.annual(limit - cost),
                      -margin.percent(cost/limit), round(margin.decimal(limit/cost), 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the independent accounting checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs=3, type=Path, help="40-bit live z and both rank files")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 65
        reprice(parser.parse_args().paths)
