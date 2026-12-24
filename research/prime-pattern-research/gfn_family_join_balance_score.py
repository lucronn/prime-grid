"""Verify the 16 paired carry schedules and score only the second eight draws."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from pathlib import Path
import re

from gfn_discovery_rotated_receipt import Sample, times
from gfn_family_four_timing_score import rounded
from gfn_family_join_stage_control import EXPECTED
from gfn_family_join_stage_score import ORDERS as CYCLE, _totals
from gfn_family_join_warm_control import EXPECTED as CONTROL
from gfn_family_join_warm_score import OFFSETS, STEPS, THREES


ORDERS = CYCLE*2
WARMUP = range(8)
SCORED = range(8, 16)
SUCCESS = "PASS BALANCED PAIR"


def parse(output):
    """Require all draws, timing intervals, sensors and ordered reference images."""
    if not isinstance(output, str) or not output.isascii():
        raise ValueError("expected ASCII trial output")
    lines = iter(output.splitlines())

    def expect(label):
        if next(lines, None) != label:
            raise ValueError("expected "+label)

    setup = {arm: times(next(lines, ""), f"SETUP {arm}", 1)[0] for arm in "KB"}
    for arm in "KB":
        expect(f"WARM {arm} 28")
    for arm in "KB":
        expect(f"FAULTS {arm} 24")

    rows, sensors = {}, []
    earliest = sum(setup.values())
    for r, order in enumerate(ORDERS):
        i = r % 8
        draw, = times(next(lines, ""), f"DRAW {r}", 1)
        earliest += draw
        for slot in range(3):
            sensor = re.fullmatch(rf"SENSOR {r} {slot} ([0-9]{{1,4}}) ([0-9]{{1,3}})",
                                  next(lines, ""))
            if not sensor or not 0 < int(sensor[1]) <= 3000 or not 0 < int(sensor[2]) <= 120:
                raise ValueError(f"invalid sensor {r} {slot}")
            sensors.append((int(sensor[1]), int(sensor[2])))
            if slot == 2:
                break
            arm = order[slot]
            label = f"TIMED {r} {arm} {OFFSETS[i]} {STEPS} {THREES[i]}"
            row = Sample(*times(next(lines, ""), label, 6), draw)
            # Printed midpoints, half-durations and boundary charges round to ns.
            if row.midpoint-row.wall/2 < earliest+row.refresh-D(".000004"):
                raise ValueError(f"overlapping timing records at {r} {arm}")
            earliest = row.midpoint+row.wall/2+row.publish+row.restore
            rows[r, arm] = row

    expect(CONTROL[0])
    expect(EXPECTED[0])
    for marker, count in (("", 8), ("REPEATED B", 8), ("BALANCED J", 16)):
        if marker:
            expect(marker)
        for r in range(count):
            expect(EXPECTED[1+(r%8)//2])
    expect(SUCCESS)
    if next(lines, None) is not None:
        raise ValueError("trailing trial output")
    return rows, setup, sensors


def _group(rows, rounds, name):
    costs = {arm: _totals(rows, arm, rounds) for arm in "BJ"}
    ratios = tuple(j/b for j, b in zip(costs["J"], costs["B"], strict=True))
    print(name, "B ms", *costs["B"], "J ms", *costs["J"], "J/B", *rounded(ratios))
    return costs, ratios


def assess(output):
    """Compare summed times with one draw, refresh, publish and restore per visit."""
    with localcontext(prec=50):
        rows, setup, sensors = parse(output)
        clocks, temps = zip(*sensors[3*SCORED.start:], strict=True)
        print("Scored pairs, steps per arm, MHz and Celsius ranges",
              len(SCORED), len(SCORED)*STEPS, min(clocks), max(clocks), min(temps), max(temps))
        print("GPU, host, host with draw + refresh + publish + restore")
        _, warmup = _group(rows, WARMUP, "Warmup")
        costs, pooled = _group(rows, SCORED, "Scored")
        print("Scored savings %", *rounded(100*(1-x) for x in pooled))
        orders, spans, pairs = {}, {}, {}
        for order in ("BJ", "JB"):
            selected = [r for r in SCORED if ORDERS[r] == order]
            _, orders[order] = _group(rows, selected, order)
        for r in SCORED[::2]:
            offset = OFFSETS[r%8]
            _, spans[offset] = _group(rows, (r, r+1), f"Span at {offset}")
        for r in SCORED:
            _, pairs[r] = _group(rows, (r,), f"Pair {r} {ORDERS[r]}")
        wins = tuple(sum(x < 1 for x in clock) for clock in zip(*pairs.values(), strict=True))
        print("J wins", *wins)
        drift = {}
        for arm in "BJ":
            early = _totals(rows, arm, SCORED[:4])
            late = _totals(rows, arm, SCORED[4:])
            drift[arm] = tuple(y/x-1 for x, y in zip(early, late, strict=True))
            print(arm, "second vs first half drift %", *rounded(100*x for x in drift[arm]))
        cold = min(temps) < 74
        unstable = any(abs(x) > D(".02") for values in drift.values() for x in values[:2])
        passed = (max(pooled[:2]) <= D(".995") and pooled[2] <= 1
                  and all(max(order[:2]) < 1 for order in orders.values())
                  and min(wins[:2]) >= 6 and not cold and not unstable)
        print("Below 74 C", cold, "GPU or host drift above 2%", unstable, "pilot passed", passed)
        return dict(setup=setup, costs=costs, ratios=pooled, orders=orders, spans=spans,
                    pairs=pairs, wins=wins, drift=drift, cold=cold, unstable=unstable,
                    warmup=warmup, passed=passed)


def _fixture(*, gpu=995, wall=995, restore=10, overrides=None):
    """At the baseline fixture J meets the 0.5% gate and ties inclusive time."""
    lines = ["SETUP K 17.000000", "SETUP B 19.000000", "WARM K 28", "WARM B 28",
             "FAULTS K 24", "FAULTS B 24"]
    now = 36
    for r, order in enumerate(ORDERS):
        lines.append(f"DRAW {r} 2.000000")
        now += 2
        for slot, arm in enumerate(order):
            lines.append(f"SENSOR {r} {slot} 855 74")
            device, host, cold = 1000, 1000, 5
            if arm == "J":
                device, host = (1300, 1300) if r < 8 else (gpu, wall)
                cold = restore
            if overrides and (r, arm) in overrides:
                device, host = overrides[r, arm]
            midpoint = now+3+host/2
            lines.append(f"TIMED {r} {arm} {OFFSETS[r%8]} {STEPS} {THREES[r%8]} "
                         f"{device:.6f} {host:.6f} {midpoint:.6f} 3.000000 4.000000 {cold:.6f}")
            now += 3+host+4+cold
        lines.append(f"SENSOR {r} 2 885 75")
    ends = [EXPECTED[i] for i in (1, 1, 2, 2, 3, 3, 4, 4)]
    return "\n".join([*lines, CONTROL[0], EXPECTED[0], *ends, "REPEATED B", *ends,
                      "BALANCED J", *ends, *ends, SUCCESS, ""])


def self_test():
    if not __debug__:
        raise RuntimeError("enable synthetic receipt checks")
    log = _fixture()
    with redirect_stdout(None):
        result = assess(log)
        assert result == assess(log.rstrip()) and result["passed"]
        assert result["ratios"] == (D(".995"), D(".995"), 1)
        assert result["warmup"][:2] == (D("1.3"), D("1.3"))
        assert result["wins"] == (8, 8, 0) and result["costs"]["B"] == (8000, 8000, 8112)
        assert tuple(result["spans"]) == (29, 1613, 3197, 4781)
        assert all(pair == result["ratios"] for pair in result["pairs"].values())
        assert not assess(_fixture(gpu=996))["passed"]
        assert not assess(_fixture(wall=996, restore=5))["passed"]
        assert not assess(_fixture(restore=11))["passed"]
        for losses in (2, 3):
            changes = {(r, "J"): (1000, 1000) for r in range(8, 8+losses)}
            trial = assess(_fixture(gpu=990, wall=990, restore=5, overrides=changes))
            assert trial["wins"] == (8-losses,)*3 and trial["passed"] == (losses == 2)
        # Two larger losses in one order preserve six wins and the pooled margin.
        changes = {(r, "J"): (1010, 1010) for r in (8, 12)}
        trial = assess(_fixture(gpu=990, wall=990, restore=5, overrides=changes))
        assert trial["orders"]["BJ"][0] == 1 and not trial["passed"]
        for late, unstable in ((1020, False), (1021, True)):
            for sample in ((late, 1000), (1000, late)):
                changes = {(r, "B"): sample for r in SCORED[4:]}
                trial = assess(_fixture(overrides=changes))
                assert trial["unstable"] == unstable and trial["passed"] != unstable
        assert assess(log.replace("SENSOR 7 2 885 75", "SENSOR 7 2 885 73"))["passed"]
        assert not assess(log.replace("SENSOR 8 0 855 74", "SENSOR 8 0 855 73"))["passed"]

    changes = [
        ("SETUP K", "SETUP J"), ("WARM B 28", "WARM B 29"), ("FAULTS K 24", "FAULTS K 23"),
        ("DRAW 8", "DRAW 0"), ("DRAW 8 2", "DRAW 8 3"), ("SENSOR 8 2", "SENSOR 8 1"),
        ("855 74", "3001 74"), ("885 75", "885 0"), ("TIMED 9 J", "TIMED 9 B"),
        ("TIMED 10 J 1613", "TIMED 10 J 1612"), ("1584 801", "1584 800"),
        ("1000.000000", "nan"), ("4.000000 5.000000", "4.000000 6.000000"),
        ("REPEATED B", "OBSERVED B"), ("BALANCED J", "BALANCED B"),
        ("DRAW 15", "STAGES 14\nDRAW 15"), (SUCCESS, "FAIL"), (SUCCESS, SUCCESS+"\nextra"),
    ]
    damaged = []
    for old, new in changes:
        assert old in log
        damaged.append(log.replace(old, new, 1))
    lines = log.splitlines()
    for i, line in enumerate(lines):
        damaged.append("\n".join(lines[:i]+lines[i+1:]))
        if line.startswith("CANONICAL "):
            words = line.split()
            words[-2:] = reversed(words[-2:])
            damaged.append("\n".join([*lines[:i], " ".join(words), *lines[i+1:]]))
    for bad in damaged:
        try:
            parse(bad)
        except ValueError:
            continue
        raise AssertionError("accepted damaged balance log")
    print("Checked balanced ordering, costs, wins and pilot thresholds. Rejected",
          len(damaged), "damaged logs")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("log", nargs="?", type=Path)
    args = cli.parse_args()
    self_test()
    if args.log:
        assess(args.log.read_text(encoding="ascii"))
