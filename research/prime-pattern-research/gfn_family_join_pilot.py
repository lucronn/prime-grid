"""Price short mixed-step observations against a fixed, independently scored search order."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil
from pathlib import Path

from flint import ctx

import gfn_family_four_roots_price as roots
from gfn_family_four_timing_score import assess


height = roots.height
square = height.margin.square
decimal = roots.decimal
annual = roots.margin.annual
STATIC = height.RATE
STRESS = F("1.03")
MIXED = square.RATE
RAW = square.menu.MIXED


def inventory(paths):
    """Recount the 337 classes and compare step costs with the independent census."""
    with redirect_stdout(None):
        counts, _ = height.check.audit.census(paths[0], paths[1:])
    classes = [(b, s, top, size) for (b, top, s), size in counts.items()]
    costs = []
    for key, (base, steps, size) in zip(counts, square.coefficients(classes), strict=True):
        b, top, s = key
        prior = 2*max(0, square.exit_cap(b, s)-13_959)
        mixed = steps*MIXED
        other = base-prior
        raw_steps = top-(s << 21)+1-steps
        assert mixed > 0 and other > 0 and raw_steps >= 0
        for multiplier in (0, 1):
            direct = height.check.audit.price(key, multiplier, 1)
            assert abs(direct-decimal(base+multiplier*mixed)) < D("1e-40")
        costs.append((size, mixed, other, raw_steps))
    assert len(costs) == 337 and counts.total() == 4_093_353
    return costs


def largest(costs, column):
    """Maximum total on any set of at most k distinct products."""
    rows = sorted(((row[column], row[0]) for row in costs), reverse=True)

    def total(k):
        used = amount = 0
        for price, size in rows:
            take = min(size, k-used)
            used += take
            amount += take*price
            if used == k:
                # The last price supports a bound for every subset, including ties.
                assert amount == k*price + sum(n*(p-price) for p, n in rows if p > price)
                return amount
        raise ValueError("insufficient distinct stock")

    return total


@dataclass(frozen=True)
class Reserve:
    plan: roots.margin.Plan
    base: F
    mixed: F
    other: F
    raw_steps: int
    excess: F

    def fixed(self, rest):
        # Every retry uses the raw kernel, priced outside primary rounding.
        assert rest >= STATIC
        return self.base+self.excess+self.plan.retry*(rest-STATIC)

    def quote(self, factor, rest):
        # Ignore favorable movement. Bound each positive increment independently.
        extra = self.mixed*max(0, factor-STATIC) + self.other*(rest-STATIC)
        # Preserve a valid fallback price if even the raw mixed price is exceeded.
        extra += self.raw_steps*max(0, factor*MIXED-rest*RAW)
        return self.fixed(rest)+1000*ceil(extra/1000)

    def boundary(self, target, rest):
        # The upward-rounded excess must fit in this many full seconds.
        room = 1000*((target-self.fixed(rest))//1000)-self.other*(rest-STATIC)
        if room < 0:
            return None
        factor = STATIC + room/self.mixed
        if factor*MIXED > rest*RAW:
            factor = (room+self.mixed*STATIC+self.raw_steps*rest*RAW)/(self.mixed+self.raw_steps*MIXED)
        assert self.quote(factor, rest) <= target < self.quote(factor+F(1, 10**15), rest)
        return factor


def reserve(plan, base, caps, setup, interval):
    mixed, other, raw_steps = (cap(plan.jobs) for cap in caps)
    retries = square.PREMIUM*plan.grants
    assert plan.retry == retries*RAW*square.SPAN
    fees = setup*(plan.jobs+retries)+interval*(318*plan.jobs+retries)
    result = Reserve(plan, base, mixed, other, raw_steps, fees)
    assert result.quote(STATIC, STATIC) == base+fees
    return result


def clocks(text):
    """Check pooled clocks, order and peak from the six-decimal log as integer ns."""
    with redirect_stdout(None):
        scored = assess(text)
    ns = {}
    for line in text.splitlines():
        if line.startswith("TIMED "):
            _, i, arm, _, _, _, gpu, host, *_ = line.split()
            ns[int(i), arm] = tuple(int(value.replace(".", "")) for value in (gpu, host))
    assert len(ns) == 16
    for name, rounds in (("mixed", (2, 3)), ("plain", (4, 5, 6, 7))):
        stats = scored["phases"][name]
        sums = {}
        for arm in "KB":
            sums[arm] = [sum(ns[i, arm][c] for i in rounds) for c in range(2)]
            assert tuple(D(t)/10**6 for t in sums[arm]) == stats["costs"][arm][:2]
        ratios = [F(b, k) for b, k in zip(sums["B"], sums["K"], strict=True)]
        assert all(abs(decimal(r)-s) < D("1e-46") for r, s in zip(ratios, stats["ratios"][:2]))
        print(name, "ns control, proposal, GPU/host % change", sums["K"], sums["B"],
              *(round(decimal(100*(r-1)), 8) for r in ratios))
    # In mixed order B K K B, removal of a constant multiplicative premium
    # must leave a nondecreasing time sequence under monotone slowdown.
    for c in (0, 1):
        first, left = ns[2, "B"][c], ns[2, "K"][c]
        right, last = ns[3, "K"][c], ns[3, "B"][c]
        lower, upper = F(first, left), F(last, right)
        if left > right or lower > upper:
            print("No consistent monotone slowdown at clock", c)
            continue
        for r in (lower, upper, lower-F(1, 10**12), upper+F(1, 10**12)):
            assert (first/r <= left <= right <= last/r) == (lower <= r <= upper)
        print("Mixed monotone slowdown interval, clock, premium %", c,
              *(round(decimal(100*(x-1)), 8) for x in (lower, upper)))
    mixed = scored["phases"]["mixed"]
    pooled = max(F(sum(ns[i, "B"][c] for i in (2, 3)), sum(ns[i, "K"][c] for i in (2, 3)))
                 for c in (0, 1))
    adverse = max(F(ns[i, "B"][c], ns[i, "K"][c]) for i in (2, 3) for c in (0, 1))
    peak = F(max(max(ns[i, "B"]) for i in (2, 3)), 1584*10**6)
    assert abs(decimal(adverse)-mixed["adverse"]) < D("1e-46")
    assert abs(decimal(peak)-mixed["peak"]) < D("1e-46")
    _, _, publish, restore, redraw = map(F, scored["peaks"]["B"])
    setup = max(0, F(scored["setup"]["B"])-F("204.122262"))
    fee = 683*max(0, redraw-F("34.324597"))+684*max(0, publish-F("12.853344"))
    fee += max(0, restore-F("160.2131"))
    print("Cold, unstable, setup and interval excess ms", scored["cold"], scored["unstable"],
          float(setup), float(fee))
    print("Mixed pooled, adverse, peak ms", *(round(decimal(x), 10) for x in (pooled, adverse, peak)))
    return {"pooled": pooled, "adverse": max(adverse, peak/MIXED)}, setup, fee


def run(paths, trial):
    factors, setup, interval = clocks(trial.read_text()) if trial else ({}, 0, 0)
    costs = inventory(paths)
    caps = [largest(costs, i) for i in range(1, 4)]
    with redirect_stdout(None):
        control = height.control_prices()[2]
    print("Matched control years", annual(control))
    for density, plans, scores, funded in roots.plans_for(paths):
        menu = []
        for plan in plans:
            prior, after = scores[plan.tick]
            assert prior < height.TARGET <= after
            base = roots.price(plan, F(1), funded)
            menu.append(reserve(plan, base, caps, setup, interval))
        best = min(menu, key=lambda r: r.base)
        expected = D("92111.947095") if density == 1 else D("93026.201518")
        assert len(menu) == 49 and best.plan.tick == 1350 and round(annual(best.base), 6) == expected
        print("Yield, base years, max mixed, max other incl retries (before premium)",
              density, annual(best.base), annual(best.mixed), annual(best.other+best.plan.retry))
        for rest in (STATIC, STRESS):
            print("Other rate multiplier", round(decimal(rest), 10))
            for label, target in (("tie", control), ("save 1%", control*F(".99"))):
                feasible = [(rate, r.plan.tick) for r in menu
                            if (rate := r.boundary(target, rest)) is not None]
                if not feasible:
                    assert min(r.quote(STATIC, rest) for r in menu) > target
                    print(label, "no headroom at floor")
                    continue
                rate, tick = max(feasible)
                assert min(r.quote(rate, rest) for r in menu) <= target
                assert min(r.quote(rate+F(1, 10**15), rest) for r in menu) > target
                print(label, "depth, premium %, ms", tick/16, round(decimal(100*(rate-1)), 9),
                      round(decimal(rate*MIXED), 9))
            for name, rate in {"floor": STATIC, **factors}.items():
                amount, tick, jobs, grants = min(
                    (r.quote(rate, rest), r.plan.tick, r.plan.jobs, r.plan.grants) for r in menu)
                print(name, tick/16, jobs, grants, annual(amount), annual(control-amount),
                      round(decimal(100*(1-amount/control)), 7), round(decimal(control/amount), 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable inventory and receipt checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("paths", type=Path, nargs=3, help="40-bit live inventory and two rank streams")
    cli.add_argument("--trial", type=Path, help="public timing log from the verified assignment")
    args = cli.parse_args()
    with ctx.workprec(224), localcontext() as context:
        context.prec = 70
        run(args.paths, args.trial)
