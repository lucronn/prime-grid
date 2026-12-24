"""Price paired original and revised 159-start lookups on the verified trio schedules.

The worker uses the legacy "grouped" receipt slot for the new bitmap.
Price panels 8 and 9 separately, using the same warmed arithmetic fees.
"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from pathlib import Path

from flint import ctx

from gfn_family_four_filter import evaluate
import gfn_family_four_trio_price as trio
import gfn_family_join_pilot as pilot
import gfn_family_join_warm_price as warm


STATIC = pilot.STATIC
# The receipt format also serves the historical 96-start trial. Bind the raw
# trial bytes and outer worker duration to the two verified filter runs.
RECEIPTS = (
    ("gfn_family_four_filter.txt", D("8.480012518999985"),
     "e3af6f997727a02ecef75a246e408e9633a033a0312dd6992ce0ca140d8a5745"),
    ("gfn_family_four_filter_repeat.txt", D("8.42115181500003"),
     "d4af42ba649c8f62b6a01bd4a266dff6a744fd5b7c169d81a4a20ae3c1615655"),
)


def paired_windows(text):
    """Combine mirrored visits before examining sensitivity to any single start."""
    windows = {}
    for row in text.splitlines():
        if not row.startswith("TRIAL "):
            continue
        fields = row.split()
        start, size, arm = map(int, fields[2:5])
        if size != trio.wave.WIDTH or start == trio.wave.WARM or arm == 0:
            continue
        pair = windows.setdefault(start, [0, 0])
        pair[arm-1] += trio.nanoseconds(fields[-1])
    assert len(windows) == 16 and all(min(pair) > 0 for pair in windows.values())
    one, three = map(sum, zip(*windows.values(), strict=True))
    savings = [1 - D(y)/x for x, y in windows.values()]
    omitted = [1 - D(three-y)/(one-x) for x, y in windows.values()]
    print("Window savings and leave-one-out ranges", min(savings), max(savings),
          min(omitted), max(omitted))


def panel(index):
    """Check both raw timing reconstructions before using either paired price."""
    name, seconds, digest = RECEIPTS[index]
    trial = Path(__file__).with_name(name)
    data = trial.read_bytes()
    assert sha256(data).hexdigest() == digest
    print("Panel, trial seconds, SHA-256", 8+index, seconds, digest)
    text = data.decode("ascii")
    assert evaluate(dict(trial=text, trial_seconds=seconds), index)
    paired_windows(text)
    with redirect_stdout(None):
        policies = trio.checked_screens(trial, replication=bool(index), trial_seconds=seconds)
    original, revised = policies["stratified"]
    print("Arm 2 / arm 1 elapsed ratios in physical band order",
          *(round(pilot.decimal(y/x), 9) for x, y in zip(original.rates, revised.rates, strict=True)))
    return policies


def prices(rows, screen, fees, funded):
    """Rebuild all 49 bills, retaining the setup charge for every started batch."""
    menu = []
    for row in rows:
        timed, batches = screen.charges(row.plan.windows)
        priced = replace(row, base=row.base+timed+batches)
        amount = priced.quote(STATIC, STATIC)
        trio.verify(amount, priced, screen, STATIC, fees, funded)
        menu.append((amount, priced, timed))
    return menu


def compare(rows, pair, fees, funded, scores):
    winners = []
    for arm, screen in enumerate(pair, 1):
        menu = prices(rows, screen, fees, funded)
        winner = min(menu, key=lambda item: (item[0], item[1].plan.jobs))
        amount, row, timed = winner
        plan = row.plan
        _, batches = screen.charges(plan.windows)
        print("Arm, bits, jobs, retry grants, timed, batch and total T4-years, adjacent delivery",
              arm, plan.tick/16, plan.jobs, plan.grants,
              *(pilot.annual(cost) for cost in (timed, batches, amount)),
              *(round(score, 16) for score in scores[plan.tick]))
        winners.append(winner)
    (base, old, _), (cost, new, _) = winners
    # The second menu holds the revised lookup at every common depth. Changing
    # the lookup alone preserves the job count and delivery score at that depth.
    fixed = next(value for value, row, _ in menu if row.plan.tick == old.plan.tick)
    assert cost <= fixed
    print("Jobs and grants avoided, T4-years saved at original depth, extra from depth choice",
          old.plan.jobs-new.plan.jobs, old.plan.grants-new.plan.grants,
          pilot.annual(base-fixed), pilot.annual(fixed-cost))
    trio.comparison("Arm 2 vs arm 1", base, menu, winners[1])


def run(paths):
    if not __debug__:
        raise RuntimeError("Enable all receipt, quota and pricing checks")
    panels = {8+i: panel(i) for i in range(len(RECEIPTS))}
    with redirect_stdout(None):
        factors, setup, interval = warm.clocks(warm.TRIAL.read_text())
    assert max(factors.values()) <= STATIC
    fees = setup, interval
    print("Static arithmetic factor, warmed setup and interval overrun ms, delivery target",
          pilot.decimal(STATIC), pilot.decimal(setup), pilot.decimal(interval), pilot.height.TARGET)
    costs = pilot.inventory(paths)
    caps = [cache(pilot.largest(costs, i)) for i in range(1, 4)]
    for density, plans, scores, funded in pilot.roots.plans_for(paths):
        assert [p.tick for p in plans] == list(range(82*16, 85*16+1))
        rows = []
        for plan in plans:
            prior, score = scores[plan.tick]
            assert prior < pilot.height.TARGET <= score
            assert plan.grants == pilot.height.check.retry_count(plan.jobs)
            rows.append(pilot.reserve(plan, plan.bill(STATIC, 0), caps, *fees))
        for index, policies in panels.items():
            for policy, pair in policies.items():
                print("Panel, relative yield, policy", index, density, policy)
                compare(rows, pair, fees, funded, scores)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit inventory and both rank streams")
    args = parser.parse_args()
    with ctx.workprec(224), localcontext(prec=70):
        run(args.paths)
