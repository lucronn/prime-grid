"""Reprice the 159-start fourth-power screen with a preheated mixed arithmetic trial."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import re

from flint import ctx

import gfn_family_four_trio_price as trio
import gfn_family_join_pilot as pilot
from gfn_family_join_warm_score import assess


STATIC = pilot.STATIC
decimal, annual = pilot.decimal, pilot.annual
SCREEN = Path(__file__).with_name("gfn_family_four_trio.txt")
TRIAL = Path(__file__).with_name("gfn_family_join_warm.txt")
ORDERS = ("KB", "BK", "BK", "KB", "KB", "BK", "BK", "KB")
SCORED = range(2, 8)
NS_PER_MS = 10**6
RATIO_TOLERANCE = F(1, 10**46)


def clocks(text):
    """Reconstruct the three prices from integer nanoseconds, independently of the scorer."""
    with redirect_stdout(None):
        result = assess(text)
    mixed = result["phases"]["mixed"]
    lines = iter(line for line in text.splitlines()
                 if line.startswith(("SETUP ", "PREHEAT ", "DRAW ", "TIMED ")))

    def read(label):
        line = next(lines)
        assert line.startswith(label+" ")
        fields = line.removeprefix(label+" ").split()
        assert all(re.fullmatch(r"[0-9]+\.[0-9]{6}", value) for value in fields)
        ns = tuple(int(value.replace(".", "")) for value in fields)
        assert min(ns) > 0
        return ns

    setup, costs, boundaries = {}, {}, {"K": [], "B": []}
    for arm in "KB":
        setup[arm], = read(f"SETUP {arm}")
        assert setup[arm] == result["setup"][arm]*NS_PER_MS
    preheat, = read("PREHEAT B 6364")
    assert preheat == result["preheat"]*NS_PER_MS
    # Twice each timestamp avoids rounding a half-nanosecond midpoint.
    earliest = 2*(sum(setup.values())+preheat)
    for i, order in enumerate(ORDERS):
        draw, = read(f"DRAW {i}")
        earliest += 2*draw
        offset = 29+1584*(i//2)
        threes = (800, 812, 801, 800)[i//2]
        for arm in order:
            gpu, host, mid, refresh, publish, restore = read(f"TIMED {i} {arm} {offset} 1584 {threes}")
            assert 2*mid-host >= earliest+2*refresh-8
            earliest = 2*mid+host+2*(publish+restore)
            costs[i, arm] = (gpu, host, host+draw+refresh+publish+restore)
            boundaries[arm].append((draw, refresh, publish, restore, draw+refresh))
    assert next(lines, None) is None
    peaks = {}
    for arm, values in boundaries.items():
        peaks[arm] = tuple(map(max, zip(*values, strict=True)))
        assert peaks[arm] == tuple(v*NS_PER_MS for v in result["peaks"][arm])

    def prices(rounds, expected):
        totals = {}
        for arm in "KB":
            rows = [costs[i, arm] for i in rounds]
            totals[arm] = tuple(map(sum, zip(*rows, strict=True)))
            if rounds == SCORED:
                assert totals[arm] == tuple(v*NS_PER_MS for v in mixed["costs"][arm])
                print(arm, "scored GPU, host and inclusive ns", *totals[arm])
        ratios = tuple(F(b, k) for b, k in zip(totals["B"], totals["K"], strict=True))
        for ratio, reference in zip(ratios, expected, strict=True):
            assert abs(ratio-F(reference)) < RATIO_TOLERANCE
        print("Rounds, GPU, host and inclusive ratios", tuple(rounds),
              *(round(decimal(r), 10) for r in ratios))
        # Draw, refresh, publication and restoration have their own reserves.
        return max(ratios[:2])

    pooled = prices(SCORED, mixed["ratios"])
    orders = []
    for order in ("KB", "BK"):
        selected = [i for i in SCORED if ORDERS[i] == order]
        orders.append(prices(selected, mixed["orders"][order]))
    mirrored = []
    for i in (2, 4, 6):
        assert ORDERS[i] == ORDERS[i+1][::-1]
        mirrored.append(prices((i, i+1), mixed["intervals"][29+1584*(i//2)]))
    peak = F(max(max(costs[i, "B"][:2]) for i in SCORED), 1584*NS_PER_MS)
    assert abs(pooled-F(mixed["worst"])) < RATIO_TOLERANCE
    assert abs(max(orders)-F(mixed["adverse"])) < RATIO_TOLERANCE
    assert abs(peak-F(mixed["peak"])) < RATIO_TOLERANCE
    adverse = max(max(orders), peak/pilot.MIXED)
    factors = {"pooled": pooled, "adverse": adverse, "mirrored": max(adverse, *mirrored)}

    # All visits contribute to peak fees. The independent preheat is trial overhead.
    _, _, publish, restore, redraw = peaks["B"]
    initial = F(max(0, setup["B"]-204_122_262), NS_PER_MS)
    excess = 683*max(0, redraw-34_324_597)+684*max(0, publish-12_853_344)
    interval = F(excess+max(0, restore-160_213_100), NS_PER_MS)
    print("Cold, unstable, setup and interval overruns ms", result["cold"], result["unstable"],
          decimal(initial), decimal(interval))
    print("Peak B ms per step, worst mirrored ratio, static floor", round(decimal(peak), 10),
          round(decimal(max(mirrored)), 10), round(decimal(STATIC), 10))
    for name, factor in factors.items():
        print(name, "measured and charged mixed premiums %",
              *(round(decimal(100*(r-1)), 9) for r in (factor, max(STATIC, factor))))
    return factors, initial, interval


def threshold(menu, target, saving):
    """Optimize over every depth on both sides of the mixed-rate boundary."""
    limits = []
    for row in menu:
        rate = row.boundary(target, STATIC)
        if rate is not None:
            limits.append((rate, row.plan.tick))
    if not limits:
        assert min(row.quote(STATIC, STATIC) for row in menu) > target
        print("Saving %", saving, "unattainable at the static floor")
        return
    rate, tick = max(limits)
    assert min(row.quote(rate, STATIC) for row in menu) <= target
    assert min(row.quote(rate+F(1, 10**15), STATIC) for row in menu) > target
    print("Saving %, depth, maximum mixed premium %, ms/step", saving, tick/16,
          round(decimal(100*(rate-1)), 9), round(decimal(rate*pilot.MIXED), 9))


def run(paths, trial):
    if not __debug__:
        raise RuntimeError("Enable the timing, inventory and pricing checks")
    factors, setup, interval = clocks(trial.read_bytes().decode("ascii"))
    with redirect_stdout(None):
        policies = trio.checked_screens(SCREEN)
        control = pilot.height.control_prices()[2]
    assert round(annual(control), 6) == D("93289.870675")
    print("Matched terminal years", annual(control))
    costs = pilot.inventory(paths)
    caps = [cache(pilot.largest(costs, i)) for i in range(1, 4)]
    for density, plans, scores, funded in pilot.roots.plans_for(paths):
        assert [plan.tick for plan in plans] == list(range(82*16, 85*16+1))
        for policy, (screen, _) in policies.items():
            print("Relative yield, 159-start screen", density, policy)
            menu = []
            for plan in plans:
                before, after = scores[plan.tick]
                assert before < pilot.height.TARGET <= after
                assert plan.grants == pilot.height.check.retry_count(plan.jobs)
                base = plan.bill(STATIC, 0)+sum(screen.charges(plan.windows))
                menu.append(pilot.reserve(plan, base, caps, setup, interval))
            threshold(menu, control, 0)
            threshold(menu, control*F(".99"), 1)
            for name, rate in {"floor": STATIC, **factors}.items():
                quotes = []
                for row in menu:
                    amount = row.quote(rate, STATIC)
                    trio.verify(amount, row, screen, rate, (setup, interval), funded)
                    quotes.append((amount, row.plan.tick, row.plan.jobs, row.plan.grants))
                amount, tick, jobs, grants = min(quotes)
                print(name, "depth, jobs, grants, years, saved years, %, speedup, adjacent delivery",
                      tick/16, jobs, grants, annual(amount), annual(control-amount),
                      round(decimal(100*(1-amount/control)), 7), round(decimal(control/amount), 9),
                      *(round(score, 16) for score in scores[tick]))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit inventory and both rank streams")
    parser.add_argument("--trial", type=Path, default=TRIAL, help="raw verified mixed T4 timing log")
    args = parser.parse_args()
    with ctx.workprec(224), localcontext(prec=70):
        run(args.paths, args.trial)
