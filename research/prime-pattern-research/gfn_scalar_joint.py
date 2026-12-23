"""Transfer protected step prices to the frozen 714-row, 424-column GFN cut."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import product

import gfn_dither_columns_replay as columns
import gfn_joint_seeds as joint
import gfn_private_prefix as policy


@cache
def population():
    """Freeze the selection at the original prices before evaluating any new rates."""
    rates, protected, _, _ = columns.prior()
    with redirect_stdout(None):
        program, full = joint.screen.schedule()
        values, _, bins, old, retry, fixed = joint.units.price_inputs()
    rule = joint.budget.transfer(old, rates, protected)
    axes, index, data = joint.inventory(values, program)
    widths, penalty = joint.width_data(values, bins, rule, rates[0])
    target, left, right, size = list(joint.greedy(index, data, penalty, 2))[-1]
    assert (target, len(left), len(right), size) == (4_550_000, 714, 424, 4_550_218)
    assert policy.digest(axes[0][left]) == "09a30a9abda5f61089dc68d201be81f736a58f51f4f9a16e09ff698e4b7e5f3b"
    assert policy.digest(axes[1][right]) == "8fe11d01723aaab818a56a3983afbbb674d1969a76ae0d84cac2937cbee7d33f"
    mask = joint.retained(index, left, right)
    menu, count, expected = joint.conditional(bins, widths, mask, old.minimum)
    values, bins = values[mask], bins[mask]
    del index, data, widths, penalty, mask
    assert count == size
    assert policy.digest(values) == "209fb67bfda013f6b34a0197eb510efe6d4853578f6016a5bf6a942dca1bf07f"
    with redirect_stdout(None):
        credit = policy.saving(full, len(left), len(right))
        profile = policy.test_signs(values, bins, rates, seed=20261221950)
    assert profile == expected
    return values, bins, menu, profile, retry, fixed, credit


def invoice(phases, draw, export):
    """Return (jobs, T4-years) at nominal and 99% density. Steps use seconds, fees ms."""
    if not __debug__:
        raise RuntimeError("enable sampling and receipt assertions")
    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        rates, _, prior_draw, prior_export = columns.prior()
        values, bins, menu, profile, retry, fixed, credit = population()
        rule = joint.budget.transfer(menu, rates, phases)
        layers = None
        if rule.shift_loss + rule.ratio*rule.premium > 0:
            cells, sizes = joint.budget.population(values, bins, rule, subset=True)
            layers = cells, sizes, joint.budget.layer_choices(rule, cells, sizes)
        fees = retry, fixed, credit, max(draw, prior_draw), max(export, prior_export)
        result = []
        for label, rate, _ in joint.BASELINES:
            jobs, _, total, _ = policy.projected(
                label, rate, menu, len(values), profile, rule, fees,
                debit=policy.EXTRA + joint.weighted.RISK, diagnostic=False, layers=layers)
            result.append((jobs, total))
        return result


@cache
def reference():
    _, protected, draw, export = columns.prior()
    base = invoice(protected, draw, export)
    assert [(jobs, round(years, 6)) for jobs, years in base] == [
        (1_653_886, D("101059.751757")), (1_670_628, D("102061.630590"))]
    return base


def controls():
    rates, protected, draw, export = columns.prior()
    base = reference()
    menu = population()[2]
    mixed, plain = protected
    for a, b in product((D(".97"), D("1.03")), repeat=2):
        phases = mixed*a, plain*b
        rule = joint.budget.transfer(menu, rates, phases)
        trimming = rule.shift_loss + rule.ratio*rule.premium > 0
        assert trimming == (a < b)
        result = invoice(phases, draw, export)
        print("Mixed and plain multipliers", a, b, "trimming", trimming)
        for (label, _, _), (_, old), (jobs, new) in zip(joint.BASELINES, base, result, strict=True):
            if a == b:
                assert (new < old) if a < 1 else (new > old)
            print(label, jobs, "T4-years", round(new, 6), "saved", round(old-new, 6))

    # Repricing the initial steps can change the quota. The additional stress
    # below instead bills the full capacity of every original and retry interval.
    extra = invoice([p + D(".000025") for p in protected], draw, export)
    for (label, _, _), (jobs, old), (new_jobs, new) in zip(joint.BASELINES, base, extra, strict=True):
        assert new > old
        print(label, "reference and +25 us jobs, T4-years", jobs, round(old, 6), new_jobs, round(new, 6))
        columns.sensitivity(jobs, old, old)


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        controls()
