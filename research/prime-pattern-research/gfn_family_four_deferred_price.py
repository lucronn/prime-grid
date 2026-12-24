"""Reprice immediate and deferred screening with the same fourth-power cost model."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
from hashlib import sha256
from pathlib import Path

from flint import ctx

import gfn_family_four_deferred_t4 as device
import gfn_family_four_filter_price as price

RECEIPTS = (
    ("gfn_family_four_deferred.txt", Decimal("7.897310528000048"),
     "fe42e9d3fa0d1e741b0cc8c2bec9791d1308788e9a2925a087f385f0d234630b"),
    ("gfn_family_four_deferred_repeat.txt", Decimal("7.514622641000017"),
     "8ee88c047d8fe5fb1e2552c822bd5ce38168028bdaaa8d24faab168e5dc2469e"),
)


def replay(index):
    name, seconds, digest = RECEIPTS[index]
    path = Path(__file__).with_name(name)
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    text = raw.decode("ascii")
    assert device.evaluate(dict(trial=text, trial_seconds=seconds), index)
    price.paired_windows(text)
    with redirect_stdout(None):
        return price.trio.checked_screens(path, replication=bool(index), trial_seconds=seconds)


def sensitivity(rows, pair):
    """Find the first depth change if only a fraction of the measured benefit persists."""
    lines = []
    for row in rows:
        before, after = (sum(screen.charges(row.plan.windows)) for screen in pair)
        fixed = row.quote(price.STATIC, price.STATIC)
        lines.append((fixed+before, before-after, row.plan))
    assert all(gain > 0 for _, gain, _ in lines)

    def cheapest(fraction):
        return min((base-fraction*gain, plan.jobs, plan.tick, plan.windows)
                   for base, gain, plan in lines)

    original, jobs, tick, _ = cheapest(0)
    slope, = (gain for _, gain, plan in lines if plan.tick == tick)
    rivals = [((base-original)/(gain-slope), plan.tick) for base, gain, plan in lines if gain > slope]
    if rivals:
        first, challenger = min(rivals)
        assert cheapest(first)[0] == original-first*slope
        print("First depth tie, fraction and bits", float(first), tick/16, challenger/16)
    for quarter in range(5):
        fraction = Fraction(quarter, 4)
        cost, count, depth, windows = cheapest(fraction)
        print("Retained gain, depth, windows, jobs avoided, saved years", fraction,
              depth/16, windows, jobs-count, price.pilot.annual(original-cost))


def run(paths):
    panels = [replay(i) for i in range(len(RECEIPTS))]
    with redirect_stdout(None):
        factors, setup, interval = price.warm.clocks(price.warm.TRIAL.read_text())
    assert max(factors.values()) <= price.STATIC
    fees = setup, interval
    pilot = price.pilot
    costs = pilot.inventory(paths)
    limits = [cache(pilot.largest(costs, i)) for i in range(1, 4)]
    print("Delivery target", pilot.height.TARGET)
    for density, plans, scores, funded in pilot.roots.plans_for(paths):
        assert [p.tick for p in plans] == list(range(82*16, 85*16+1))
        rows = []
        for plan in plans:
            before, score = scores[plan.tick]
            assert before < pilot.height.TARGET <= score
            assert plan.grants == pilot.height.check.retry_count(plan.jobs)
            rows.append(pilot.reserve(plan, plan.bill(price.STATIC, 0), limits, *fees))
        for number, policies in enumerate(panels, 8):
            for policy, pair in policies.items():
                print("Panel, relative yield, policy", number, density, policy)
                price.compare(rows, pair, fees, funded, scores)
                if policy == "stratified" and density == 1:
                    sensitivity(rows, pair)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all receipt and cost checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("paths", type=Path, nargs=3, help="40-bit inventory and both rank streams")
    with ctx.workprec(224), localcontext(prec=70):
        run(cli.parse_args().paths)
