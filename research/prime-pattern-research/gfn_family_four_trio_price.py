"""Price two fourth-power screens against the same matched T4 trial and terminal budget."""

from argparse import ArgumentParser
from bisect import bisect_right
from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import ceil
from pathlib import Path
import re

from flint import ctx

import gfn_family_four_joint as joint
import gfn_family_four_roots_price as roots
import gfn_family_four_trio_score as scorer
import gfn_family_four_wave_receipt as wave
import gfn_family_join_pilot as pilot


STATIC = pilot.STATIC
decimal, annual = roots.decimal, pilot.annual
ARMS = (0, 1, 2)
KERNELS = (*wave.KERNELS, ("grouped", 320, 32388))
PILOT = Path(__file__).with_name("gfn_family_join_pilot.txt")


def nanoseconds(value):
    if not re.fullmatch(r"[0-9]+\.[0-9]{9}", value):
        raise ValueError(f"Expected seconds with nine decimal places, got {value!r}")
    ns = int(value.replace(".", ""))
    if ns <= 0:
        raise ValueError("Nonpositive trial duration")
    return ns


def duration(lines, key):
    label, value = next(lines).split()
    assert label == key
    return nanoseconds(value)


def read_group(lines, bits, start, length, order):
    """Read the raw rows independently. Only the two fourth-power arms share results."""
    clocks = [[], [], []]
    reference = {}
    for arm in order:
        physical = bits
        origin = start
        family = int(arm != 0)
        if family:
            physical, origin = (45, 1 << 20) if bits == 41 else (bits+2, start)
        row = next(lines).split()
        if len(row) != 13 or row[:5] != ["TRIAL", str(physical), str(origin), str(length), str(arm)]:
            raise ValueError(f"Expected arm {arm} at {origin}, {physical} bits, length {length}")
        masked, passed, probes, hits = map(int, row[5:9])
        assert 0 < passed <= masked <= length and 0 < probes <= passed*wave.SIZE**2
        assert 0 <= hits <= probes and all(re.fullmatch("[0-9a-f]{16}", h) for h in row[9:12])
        gate, hit_hash, keys = (int(h, 16) for h in row[9:12])
        outcome = masked, passed, hits, gate, hit_hash, keys
        assert reference.setdefault(family, (outcome, probes)) == (outcome, probes)
        if length == wave.SMALL:
            assert outcome == wave.expected_control(bits, family)
            assert probes == wave.CONTROL_PROBES[wave.CONTROL_BITS.index(bits)][family]
        else:
            assert length == wave.WIDTH and hits == hit_hash == keys == 0
        clocks[arm].append(nanoseconds(row[12]))
    return clocks


@dataclass(frozen=True)
class Screen:
    rates: tuple
    setup: F

    def charges(self, windows):
        timed = joint.timed(windows, self.rates)*roots.depth.RESERVE
        batches = (windows-roots.depth.EARLY+63)//64
        return timed, batches*self.setup


def screens(text, run, totals_checked):
    """Sum the two visits at each start before taking any price ratios."""
    lines = iter(row for row in text.splitlines() if not row.startswith("SENSOR "))
    with redirect_stdout(None):
        wave.resources(lines, KERNELS)
    setup_ns = duration(lines, "SETUP")
    elapsed = setup_ns
    for bits in wave.CONTROL_BITS:
        controls = read_group(lines, bits, 1 << (bits-23), wave.SMALL, ARMS)
        elapsed += sum(values[0] for values in controls)
    warm = read_group(lines, 81, wave.WARM, wave.WIDTH, ARMS)
    elapsed += sum(values[0] for values in warm)

    schedule = wave.windows(8+run)
    assert len(schedule) == 16 and len({start for _, start, _ in schedule} | {wave.WARM}) == 17
    bands = [[0, 0, 0] for _ in range(14)]
    widths = {bits: [0, 0, 0] for bits in range(71, 84)}
    visits = [0]*14
    peaks = [0, 0, 0]
    for i, (bits, start, first) in enumerate(schedule):
        u, v = (1, 2) if i % 4 < 2 else (2, 1)
        order = (0, u, v, v, u, 0) if first == 0 else (u, v, 0, 0, v, u)
        clocks = read_group(lines, bits, start, wave.WIDTH, order)
        index, remainder = divmod(start, wave.WIDTH)
        band = bisect_right(joint.EDGES, index)-1
        assert not remainder and 0 <= band < 14 and bits == index.bit_length()+44
        visits[band] += 1
        for arm, pair in enumerate(clocks):
            assert len(pair) == 2
            bands[band][arm] += sum(pair)
            widths[bits][arm] += sum(pair)
            peaks[arm] = max(peaks[arm], *pair)
    assert visits == [1]*10+[2, 2, 1, 1]
    totals = tuple(map(sum, zip(*bands, strict=True)))
    assert totals == tuple(map(sum, zip(*widths.values(), strict=True)))
    assert totals == totals_checked
    wall = duration(lines, "WALL")
    assert elapsed+sum(totals) <= wall
    assert next(lines) == "PASS FOUR TRIO" and next(lines, None) is None
    print("Setup, warm, scored, peaks, wall ns", setup_ns, *(v[0] for v in warm), totals, peaks, wall)
    for low, high, row in zip(joint.EDGES[:-1], joint.EDGES[1:], bands, strict=True):
        print("Window interval and three ns sums", low, high, *row)

    assert joint.BASE_MS == F("70.374079") and joint.BASE_SETUP == F("353.919623")
    setup = F(setup_ns, 10**6)
    stratified, uniform = [], []
    for arm in (1, 2):
        pooled = F(totals[arm], totals[0])
        worst = max(F(row[arm], row[0]) for row in widths.values())
        peak = F(peaks[arm], 70_374_079)
        setup_ratio = F(setup_ns, 353_919_623)
        stress = max(pooled, worst, peak, setup_ratio)
        print("Arm, pooled, worst width, peak, setup, uniform ratio", arm,
              *(round(decimal(r), 10) for r in (pooled, worst, peak, setup_ratio, stress)))
        rates = tuple(joint.BASE_MS*F(row[arm], row[0]) for row in bands)
        stratified.append(Screen(rates, max(setup, joint.BASE_SETUP)))
        uniform.append(Screen((joint.BASE_MS*stress,)*14, joint.BASE_SETUP*stress))
    return {"stratified": stratified, "uniform": uniform}


def verify(amount, row, screen, factor, fees, funded):
    """Rebuild a winning bill from the independent prefix quote and physical widths."""
    plan = row.plan
    quote = roots.height.check.quote(plan.windows, D(0), decimal(STATIC), funded)
    total = quote(plan.jobs)
    # Stop at the physical cutoff. The 85-bit interval is split in a 1:3 ratio.
    left = 2**26
    for i, rate in enumerate(screen.rates):
        right = 2**(27+i) if i < 12 else (5*2**36 if i == 12 else 2**39)
        count = min(right, plan.windows)-left
        assert count > 0
        total += count*decimal(rate)*25/16
        left += count
        if left == plan.windows:
            break
    assert left == plan.windows
    total += (1+(left-2**26-1)//64)*decimal(screen.setup)
    setup, interval = map(decimal, fees)
    retries = D("1.05")*roots.height.check.retry_count(plan.jobs)
    total += plan.jobs*(setup+318*interval)+retries*(setup+interval)
    extra = decimal(row.mixed)*max(0, decimal(factor)-decimal(STATIC))
    extra += row.raw_steps*max(0, decimal(factor*pilot.MIXED)-decimal(STATIC*pilot.RAW))
    total += 1000*ceil(extra/1000)
    assert abs(total-decimal(amount)) < D("1e-24")


def comparison(label, target, menu, winner):
    """Reoptimize the timed rate to a tie with setup, arithmetic and all fees held fixed."""
    cost = winner[0]
    room, tick = max(((target-amount)/timed, row.plan.tick) for amount, row, timed in menu)
    assert min(amount+room*timed for amount, _, timed in menu) == target
    print(label, "saved years, %, speedup, timed price room % for tie, tie bits",
          annual(target-cost), round(decimal(100*(1-cost/target)), 7),
          round(decimal(target/cost), 9), round(decimal(100*room), 8), tick/16)


def report(data, policies, control, factors, setup, interval, caps):
    density, plans, scores, funded = data
    assert [p.tick for p in plans] == list(range(82*16, 85*16+1))
    base = []
    for plan in plans:
        prior, score = scores[plan.tick]
        assert prior < roots.height.TARGET <= score
        original = roots.price(plan, F(1), funded)
        assert original == plan.bill(STATIC, 0)+roots.depth.screen(plan.windows)
        base.append(pilot.reserve(plan, original, caps, setup, interval))
    best = min(base, key=lambda row: row.base)
    expected = (1_548_532, D("92111.947095")) if density == 1 else (1_564_182, D("93026.201518"))
    assert best.plan.tick == 1350 and (best.plan.jobs, round(annual(best.base), 6)) == expected
    print("Relative yield, original static bits, jobs and years", density,
          best.plan.tick/16, best.plan.jobs, annual(best.base))

    for name, factor in {"static": STATIC, **factors}.items():
        fees = (0, 0) if name == "static" else (setup, interval)
        for policy, pair in policies.items():
            ungrouped = None
            for arm, screen in enumerate(pair, 1):
                menu = []
                for row in base:
                    plan = row.plan
                    timed, batches = screen.charges(plan.windows)
                    cost = row.base-roots.depth.screen(plan.windows)+timed+batches
                    priced = replace(row, base=cost, excess=0 if name == "static" else row.excess)
                    menu.append((priced.quote(factor, STATIC), priced, timed))
                winner = min(menu, key=lambda result: result[0])
                amount, row, timed = winner
                plan = row.plan
                verify(amount, row, screen, factor, fees, funded)
                print(name, policy, "arm, bits, jobs, grants, timed years, total years, delivery",
                      arm, plan.tick/16, plan.jobs, plan.grants, annual(timed), annual(amount),
                      *(round(score, 16) for score in scores[plan.tick]))
                comparison("Vs terminal", control, menu, winner)
                if arm == 1:
                    ungrouped = winner
                else:
                    comparison("Vs ungrouped", ungrouped[0], menu, winner)
                    print("Jobs avoided by grouping", ungrouped[1].plan.jobs-plan.jobs)
                if name == "pooled":
                    limits = [(rate, candidate.plan.tick) for _, candidate, _ in menu
                              if (rate := candidate.boundary(control, STATIC)) is not None]
                    if limits:
                        rate, tick = max(limits)
                        assert min(c.quote(rate+F(1, 10**15), STATIC) for _, c, _ in menu) > control
                        print("Mixed premium % at terminal tie with pilot fees, bits",
                              round(decimal(100*(rate-1)), 9), tick/16)
                    else:
                        assert min(c.quote(STATIC, STATIC) for _, c, _ in menu) > control
                        print("Terminal tie unavailable at static mixed floor with pilot fees")


def checked_screens(trial, replication=False, trial_seconds=None):
    data = trial.read_bytes()
    if trial_seconds is None:
        # The public log omits the outer worker clock. Bind that clock to
        # the verified trial bytes unless reading another signed-off run.
        if replication or sha256(data).hexdigest() != "1fd9d5d92bb599b1084ff29529f7db0d509229c28d4c42bc20f11810fb90a593":
            raise ValueError("Supply the measured trial duration for a different log")
        trial_seconds = D("8.296099019999986")
    text = data.decode("ascii")
    result = scorer.verify(dict(trial=text, trial_seconds=trial_seconds), int(replication))
    keys = ("all", "half0", "half1", "159-first", "grouped-first")
    faster = all(result["ratios"][key] < 1 for key in keys)
    print("Positive short grouping result", result["two_blocks"] and faster)
    totals = tuple(10**9*t for t in result["totals"])
    return screens(text, int(replication), totals)


def run(paths, trial, replication, trial_seconds):
    policies = checked_screens(trial, replication, trial_seconds)
    factors, setup, interval = pilot.clocks(PILOT.read_text())
    costs = pilot.inventory(paths)
    caps = [pilot.largest(costs, i) for i in range(1, 4)]
    with redirect_stdout(None):
        control = roots.height.control_prices()[2]
    assert round(annual(control), 6) == D("93289.870675")
    print("Matched terminal incumbent years", annual(control))
    for data in roots.plans_for(paths):
        report(data, policies, control, factors, setup, interval, caps)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all receipt and pricing checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit inventory and both rank streams")
    parser.add_argument("--trial", type=Path, required=True, help="raw three-arm T4 stdout")
    parser.add_argument("--replication", action="store_true", help="use the second frozen schedule")
    parser.add_argument("--trial-seconds", type=D, help="outer worker duration for a new report")
    args = parser.parse_args()
    with ctx.workprec(224), localcontext(prec=70):
        run(args.paths, args.trial, args.replication, args.trial_seconds)
