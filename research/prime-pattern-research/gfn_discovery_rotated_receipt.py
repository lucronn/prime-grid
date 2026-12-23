"""Replay the paired K and B timing log with the two checkpoint costs included."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re
from typing import NamedTuple

from gfn_discovery_even_receipt import times


ORDERS = ("KB", "BK", "BK", "KB", "KB", "BK")
OFFSETS = (29, 29, 1613, 1613, 3197, 3197)
STEPS = (1584, 1584, 1584, 1584, 1537, 1537)
THREES = {"K": (800, 800, 812, 812, 0, 0), "B": (762, 762, 763, 763, 0, 0)}
SUCCESS = "PASS ROTATED PAIR"
# Freeze the original power margins even when a later price bound is tighter.
LIMITS = {"nominal": D("1.01437367"), "1% yield loss": D("1.00385959")}


class Sample(NamedTuple):
    gpu: D
    wall: D
    midpoint: D
    refresh: D
    publish: D
    restore: D
    draw: D

    def costs(self):
        # Each stand-alone arm needs one draw even though a pair shares it.
        return self.gpu, self.wall, self.wall+self.draw+self.refresh+self.publish+self.restore


def parse(output):
    if not isinstance(output, str) or not output.isascii():
        raise ValueError("expected ASCII trial output")
    lines = iter(output.splitlines())

    def expect(label):
        if next(lines, None) != label:
            raise ValueError("expected "+label)

    sensors = []

    def sensor(r, slot):
        match = re.fullmatch(rf"SENSOR {r} {slot} ([0-9]+) ([0-9]+)", next(lines, ""))
        if not match or int(match[1]) == 0:
            raise ValueError(f"invalid sensor {r} {slot}")
        sensors.append((int(match[1]), int(match[2])))

    setup = {arm: times(next(lines, ""), f"SETUP {arm}", 1)[0] for arm in "KB"}
    for arm in "KB":
        expect(f"WARM {arm} 28")
    for arm in "KB":
        expect(f"FAULTS {arm} 24")
    rows = {}
    earliest = D(0)
    for r, order in enumerate(ORDERS):
        draw, = times(next(lines, ""), f"DRAW {r}", 1)
        earliest += draw
        for slot, arm in enumerate(order):
            sensor(r, slot)
            label = f"TIMED {r} {arm} {OFFSETS[r]} {STEPS[r]} {THREES[arm][r]}"
            row = Sample(*times(next(lines, ""), label, 6), draw)
            # Two midpoints and half-durations, plus up to four intervening
            # costs, each rounded to the nearest nanosecond in the log.
            if row.midpoint-row.wall/2 < earliest+row.refresh-D(".000004"):
                raise ValueError(f"overlapping timing records at {r} {arm}")
            earliest = row.midpoint+row.wall/2+row.publish+row.restore
            rows[r, arm] = row
        sensor(r, 2)
    for arm in "KB":
        expect(f"VERIFIED {arm} -1 28 2097152")
        for r, (offset, steps) in enumerate(zip(OFFSETS, STEPS, strict=True)):
            expect(f"VERIFIED {arm} {r} {offset+steps-1} 2097152")
    expect(SUCCESS)
    if next(lines, None) is not None:
        raise ValueError("trailing trial output")
    return rows, setup, sensors


def totals(rows, rounds):
    result = {}
    for arm in "KB":
        costs = [rows[r, arm].costs() for r in rounds]
        result[arm] = tuple(map(sum, zip(*costs, strict=True)))
    return result


def ratios(costs):
    return tuple(b/k for k, b in zip(costs["K"], costs["B"], strict=True))


def assess(output: str):
    """Report ratios of summed times. The final two pairs follow a plain fork."""
    with localcontext() as context:
        context.prec = 50
        rows, setup, sensors = parse(output)
        clocks, temps = zip(*sensors, strict=True)
        print("MHz and Celsius ranges", min(clocks), max(clocks), min(temps), max(temps))
        print("Setup K, B, maximum ms", setup["K"], setup["B"], max(setup.values()))
        peaks = {}
        for arm in "KB":
            values = [rows[r, arm] for r in range(6)]
            peaks[arm] = (max(x.draw for x in values), max(x.refresh for x in values),
                          max(x.publish for x in values), max(x.restore for x in values),
                          max(x.draw+x.refresh for x in values))
            print(arm, "max ms for draw, refresh, publish, restore, draw + refresh", *peaks[arm])

        print("B/K ratios for GPU, wall, wall with draw + refresh + publish + restore")
        pairs = []
        for r, order in enumerate(ORDERS):
            pair = ratios(totals(rows, (r,)))
            pairs.append(pair)
            phase = ("warmup mixed", "second mixed", "plain fork")[r//2]
            print("Round", r, phase, order, *(round(x, 9) for x in pair))
        summary = {"setup": setup, "peaks": peaks, "pairs": pairs}
        for name, rounds in (("primary", range(2, 6)), ("all", range(6))):
            costs = totals(rows, rounds)
            pooled = ratios(costs)
            by_order = {}
            for order in ("KB", "BK"):
                selected = [r for r in rounds if ORDERS[r] == order]
                by_order[order] = ratios(totals(rows, selected))
            full = {arm: costs[arm][2]+setup[arm] for arm in "KB"}
            print(name, "steps per arm", sum(STEPS[r] for r in rounds))
            for arm in "KB":
                print(arm, "GPU, wall, with boundaries, with boundaries and setup ms",
                      *costs[arm], full[arm])
            print(name, "B/K pooled", *(round(x, 9) for x in pooled),
                  "with boundaries and setup", round(full["B"]/full["K"], 9))
            for order, subset in by_order.items():
                print(name, "B/K in order", order, *(round(x, 9) for x in subset))
            phases = {}
            for phase, selected in (("mixed", [r for r in rounds if r < 4]), ("plain", (4, 5))):
                phases[phase] = ratios(totals(rows, selected))
                print(name, phase, "B/K pooled", *(round(x, 9) for x in phases[phase]))
            # A gain on one phase cannot offset a failed power margin on the other.
            # The third ratio includes boundaries, which are priced separately.
            worst = tuple(max(phase[i] for phase in phases.values()) for i in (0, 1))
            print(name, "slower phase B/K on GPU and wall", *(round(x, 9) for x in worst))
            summary[name] = dict(costs=costs, ratios=pooled, orders=by_order, full=full,
                                 phases=phases, worst=worst)
        worst = max(summary["primary"]["worst"])
        summary["within_margin"] = {name: worst < limit for name, limit in LIMITS.items()}
        print("Primary power sensitivity only, below frozen limits", summary["within_margin"])
        return summary


def fixture(proposal=None):
    """An order effect and a slower B warmup make incorrect pooling visible."""
    lines = ["SETUP K 17.000000", "SETUP B 19.000000", "WARM K 28", "WARM B 28",
             "FAULTS K 24", "FAULTS B 24"]
    now = 0
    for r, order in enumerate(ORDERS):
        lines.append(f"DRAW {r} 2.000000")
        now += 2
        for slot, arm in enumerate(order):
            lines.append(f"SENSOR {r} {slot} 855 70")
            gpu = 100 if arm == "K" else (120 if r < 2 else 90+4*slot)
            host = gpu+2
            if proposal and arm == "B" and r >= 2:
                gpu, host = proposal[r//2-1]
            restore = 5 if arm == "K" else 9
            midpoint = now+3+host/2
            lines.append(f"TIMED {r} {arm} {OFFSETS[r]} {STEPS[r]} {THREES[arm][r]} "
                         f"{gpu:.6f} {host:.6f} {midpoint:.6f} 3.000000 4.000000 {restore:.6f}")
            now += 3+host+4+restore
        lines.append(f"SENSOR {r} 2 855 71")
    for arm in "KB":
        for r, end in enumerate((28, 1612, 1612, 3196, 3196, 4733, 4733), -1):
            lines.append(f"VERIFIED {arm} {r} {end} 2097152")
    return "\n".join([*lines, SUCCESS])+"\n"


def self_test():
    if not __debug__:
        raise RuntimeError("enable synthetic receipt checks")
    log = fixture()
    changes = (
        ("SETUP B", "SETUP K"), ("WARM B 28", "WARM B 27"), ("FAULTS K 24", "FAULTS K 23"),
        ("DRAW 1", "DRAW 0"), ("SENSOR 2 2", "SENSOR 2 1"), ("855 70", "NaN 70"),
        ("TIMED 2 B", "TIMED 2 K"), ("1613 1584 812", "1612 1584 812"),
        ("1584 763", "1584 762"), ("1537 0", "1537 1"), ("1537 0", "1584 0"),
        ("100.000000", "nan"), ("102.000000", "-1.000000"), ("56.000000", "55.000000"),
        ("4.000000 5.000000", "4.000000 6.000000"), ("2.000000\nSENSOR 1", "3.000000\nSENSOR 1"),
        ("VERIFIED K -1", "VERIFIED K 0"), ("VERIFIED B 5 4733", "VERIFIED B 5 4780"),
        ("2097152", "2097151"), (SUCCESS, "FAIL"), (SUCCESS, SUCCESS+"\ntrailing"),
    )
    with redirect_stdout(None):
        result = assess(log)
        assert assess(log.rstrip()) == result
        primary = result["primary"]
        assert primary["costs"] == {"K": (400, 408, 464), "B": (368, 376, 448)}
        assert primary["full"] == {"K": 481, "B": 467}
        assert primary["orders"]["KB"][0] == D(".94") and primary["orders"]["BK"][0] == D(".90")
        assert primary["ratios"][0] == D(".92") and result["all"]["ratios"][0] > 1
        assert result["peaks"]["B"] == (2, 3, 4, 9, 5)
        assert all(result["within_margin"].values())
        assert result["all"]["phases"]["mixed"][0] == D("1.06")
        # Equal aggregate times and equal order totals conceal a 2% mixed regression.
        reversal = assess(fixture(((102, 104), (98, 100))))
        assert reversal["primary"]["ratios"][:2] == (1, 1)
        assert all(v[:2] == (1, 1) for v in reversal["primary"]["orders"].values())
        assert reversal["primary"]["worst"][0] == D("1.02")
        assert not any(reversal["within_margin"].values())
        # A wall-only delay on the plain fork is between the two frozen limits.
        delay = assess(fixture(((100, 102), (100, 103))))
        assert delay["primary"]["worst"][0] == 1
        assert delay["within_margin"] == {"nominal": True, "1% yield loss": False}
        for old, new in changes:
            assert old in log
            try:
                assess(log.replace(old, new, 1))
            except ValueError:
                continue
            raise AssertionError("accepted damage to "+old)
    print("Rotated pair receipts accepted 4, damaged receipts rejected", len(changes))


if __name__ == "__main__":
    self_test()
