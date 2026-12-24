"""Validate the paired B and instrumented J log and price the observed stages."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from pathlib import Path
import re

from gfn_discovery_rotated_receipt import Sample, times
from gfn_family_four_timing_score import rounded
from gfn_family_join_stage_control import EXPECTED
from gfn_family_join_warm_control import EXPECTED as CONTROL
from gfn_family_join_warm_score import OFFSETS, SCORED, STEPS, THREES


ORDERS = ("BJ", "JB", "JB", "BJ", "BJ", "JB", "JB", "BJ")
SUCCESS = "PASS STAGE PAIR"
STAGES = ("opening", "middle", "pipeline1", "pipeline3", "inverse", "exit")


def parse(output):
    """Require the entire launch schedule, both redraws and the pinned checkpoints."""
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

    rows, sensors, stages = {}, [], {}
    earliest = sum(setup.values())
    for r, order in enumerate(ORDERS):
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
            label = f"TIMED {r} {arm} {OFFSETS[r]} {STEPS} {THREES[r]}"
            row = Sample(*times(next(lines, ""), label, 6), draw)
            # Allow four nanoseconds for rounding adjacent printed intervals.
            if row.midpoint-row.wall/2 < earliest+row.refresh-D(".000004"):
                raise ValueError(f"overlapping timing records at {r} {arm}")
            earliest = row.midpoint+row.wall/2+row.publish+row.restore
            rows[r, arm] = row
            if arm == "J":
                ones = STEPS-1-THREES[r]  # Every separate exit uses multiplier one.
                label = f"STAGES {r} 1 {STEPS} {ones} {THREES[r]} 1 1"
                stages[r] = times(next(lines, ""), label, len(STAGES))
                if abs(sum(stages[r])-row.gpu) > D(".02"):
                    raise ValueError(f"stage times disagree with GPU interval {r}")

    expect(CONTROL[0])
    expect(EXPECTED[0])
    for arm in "BJ":
        if arm == "J":
            expect("OBSERVED J")
        for checkpoint in EXPECTED[1:]:
            expect(checkpoint)
            expect(checkpoint)
    expect(SUCCESS)
    if next(lines, None) is not None:
        raise ValueError("trailing trial output")
    return rows, setup, sensors, stages


def _totals(rows, arm, rounds):
    costs = [rows[r, arm].costs() for r in rounds]
    return tuple(map(sum, zip(*costs, strict=True)))


def _ratios(rows, rounds):
    base = _totals(rows, "B", rounds)
    observed = _totals(rows, "J", rounds)
    return tuple(j/b for j, b in zip(observed, base, strict=True))


def assess(output):
    """Pool by elapsed time, counting the shared draw once for each arm."""
    with localcontext(prec=50):
        rows, setup, sensors, stages = parse(output)
        clocks, temps = zip(*sensors[3*SCORED.start:], strict=True)
        print("Scored pairs, steps per arm, MHz and Celsius ranges",
              len(SCORED), len(SCORED)*STEPS, min(clocks), max(clocks), min(temps), max(temps))
        print("J/B ratios in GPU, host, inclusive order")
        pooled = _ratios(rows, SCORED)
        print("Pooled", *rounded(pooled))
        orders, spans, drift = {}, {}, {}
        for order in ("BJ", "JB"):
            orders[order] = _ratios(rows, [r for r in SCORED if ORDERS[r] == order])
            print(order, *rounded(orders[order]))
        for r in SCORED[::2]:
            spans[OFFSETS[r]] = _ratios(rows, (r, r+1))
            print("Both draws at", OFFSETS[r], *rounded(spans[OFFSETS[r]]))
        for arm in "BJ":
            early = _totals(rows, arm, SCORED[:3])
            late = _totals(rows, arm, SCORED[3:])
            drift[arm] = tuple(y/x-1 for x, y in zip(early, late, strict=True))
            print(arm, "second vs first half drift %", *rounded(100*x for x in drift[arm]))
        cold = min(temps) < 74
        unstable = any(abs(x) > D(".02") for values in drift.values() for x in values[:2])
        sensitive = any(abs(x-1) > D(".01") for values in (pooled, *orders.values())
                        for x in values[:2])
        print("Below 74 C", cold, "GPU or host drift above 2%", unstable,
              "pooled or order change above 1%", sensitive)

        # Shares use the outer J event. The pipeline combines both columns and carry.
        gpu = sum(rows[r, "J"].gpu for r in SCORED)
        totals = tuple(map(sum, zip(*(stages[r] for r in SCORED), strict=True)))
        shares = dict(zip(STAGES, (x/gpu for x in totals), strict=True))
        print("J GPU ms", gpu, "stage shares % in", *STAGES, "order")
        print(*rounded(100*x for x in shares.values()))
        shares["pipeline"] = (totals[2]+totals[3])/gpu
        ranges = {}
        for name, indices in (("middle", (1,)), ("pipeline", (2, 3))):
            values = [sum(stages[r][i] for i in indices)/rows[r, "J"].gpu for r in SCORED]
            ranges[name] = min(values), max(values)
            summary = shares[name], *ranges[name]
            print(name, "pooled, minimum, maximum share %", *rounded(100*x for x in summary))

        threes = sum(THREES[r] for r in SCORED)
        ones = (STEPS-1)*len(SCORED)-threes
        per_one, per_three = totals[2]/ones, totals[3]/threes
        saving = (totals[3]-threes*per_one)/gpu
        print("Pipeline 1 and 3 launches", ones, threes, "ms per launch",
              *rounded((per_one, per_three)))
        print("Total J GPU saving % if all threes cost as much as ones", round(100*saving, 9))
        # Compare the multipliers inside each span too. A time trend can affect
        # pooled rates if the share of threes changes over the run.
        premiums = []
        gaps = []
        for r in SCORED:
            n3 = THREES[r]
            n1 = STEPS-1-n3
            middle = stages[r][1]/STEPS
            one, three = stages[r][2]/n1, stages[r][3]/n3
            premiums.append(three/one-1)
            gaps.append(abs(three-one)/(middle+max(three, one)))
        print("Triple premium % by visit", *rounded(100*x for x in premiums))
        print("Largest within-visit difference % between hypothetical constant scripts",
              round(100*max(gaps), 9))
        print("Maximum stage sum error ms", max(abs(sum(v)-rows[r, "J"].gpu)
                                                 for r, v in stages.items()))
        for target in (D("4.14"), D("5.36")):
            print("Total reduction %", target, "required % from middle alone or pipeline alone",
                  *rounded((target/shares["middle"], target/shares["pipeline"])))
        return dict(setup=setup, ratios=pooled, orders=orders, spans=spans, drift=drift,
                    cold=cold, unstable=unstable, sensitive=sensitive, shares=shares,
                    ranges=ranges, per_launch=(per_one, per_three), saving=saving,
                    premiums=premiums, gaps=gaps)


def _fixture(delta=10, late_gpu=0, late_wall=0):
    lines = ["SETUP K 17.000000", "SETUP B 19.000000", "WARM K 28", "WARM B 28",
             "FAULTS K 24", "FAULTS B 24"]
    now = 36
    for r, order in enumerate(ORDERS):
        lines.append(f"DRAW {r} 2.000000")
        now += 2
        for slot, arm in enumerate(order):
            lines.append(f"SENSOR {r} {slot} 855 74")
            gpu = wall = 1000
            if arm == "J":
                gpu = wall = 1300 if r < 2 else 1000+(2*slot-1)*delta
                if r >= 5:
                    gpu += late_gpu
                    wall += late_wall
            restore = 5 if arm == "B" else 7
            midpoint = now+3+wall/2
            lines.append(f"TIMED {r} {arm} {OFFSETS[r]} {STEPS} {THREES[r]} "
                         f"{gpu:.6f} {wall:.6f} {midpoint:.6f} 3.000000 4.000000 {restore:.6f}")
            now += 3+wall+4+restore
            if arm == "J":
                threes, ones = THREES[r], 1583-THREES[r]
                middle = gpu-3-ones/4-threes/2
                lines.append(f"STAGES {r} 1 1584 {ones} {threes} 1 1 1.000000 "
                             f"{middle:.6f} {ones/4:.6f} {threes/2:.6f} 1.000000 1.000000")
        lines.append(f"SENSOR {r} 2 885 75")
    ends = [EXPECTED[i] for i in (1, 1, 2, 2, 3, 3, 4, 4)]
    return "\n".join([*lines, CONTROL[0], EXPECTED[0], *ends, "OBSERVED J", *ends, SUCCESS, ""])


def self_test():
    if not __debug__:
        raise RuntimeError("enable synthetic receipt checks")
    log = _fixture()
    with redirect_stdout(None), localcontext(prec=50):
        result = assess(log)
        assert result == assess(log.rstrip())
        assert result["ratios"] == (1, 1, D(1016)/1014)
        assert all(x == result["ratios"] for x in result["spans"].values())
        assert result["orders"]["BJ"][0] == D("1.01") and result["orders"]["JB"][0] == D(".99")
        assert result["per_launch"] == (D(".25"), D(".5"))
        assert result["saving"] == D("1206.5")/6000
        assert result["premiums"] == [1]*len(SCORED)
        assert all(D(".3") < gap < D(".4") for gap in result["gaps"])
        assert result["shares"]["middle"] == D(2401)/6000
        assert result["shares"]["pipeline"] == D(3581)/6000
        assert not (result["cold"] or result["unstable"] or result["sensitive"])
        assert assess(_fixture(delta=11))["sensitive"]
        assert not assess(_fixture(delta=0, late_gpu=20))["unstable"]
        assert assess(_fixture(delta=0, late_gpu=21))["unstable"]
        assert assess(_fixture(delta=0, late_wall=21))["unstable"]
        assert not assess(log.replace("SENSOR 1 2 885 75", "SENSOR 1 2 885 73"))["cold"]
        assert assess(log.replace("SENSOR 7 2 885 75", "SENSOR 7 2 885 73"))["cold"]

    stage = "STAGES 2 1 1584 771 812 1 1 "
    parse(log.replace(stage+"1.000000", stage+"1.020000"))
    changes = [
        ("SETUP K", "SETUP J"), ("WARM B 28", "WARM B 29"), ("FAULTS K 24", "FAULTS K 23"),
        ("DRAW 0", "PREHEAT B 6364 10.000000\nDRAW 0"), ("DRAW 1 2", "DRAW 1 3"),
        ("SENSOR 0 2", "SENSOR 0 1"), ("855 74", "3001 74"), ("885 75", "885 0"),
        ("TIMED 2 J", "TIMED 2 B"), ("2 J 1613", "2 J 1612"), ("1584 801", "1584 800"),
        ("1000.000000", "nan"), ("4.000000 5.000000", "4.000000 6.000000"),
        (stage, "STAGES 2 1 1584 772 811 1 1 "), (stage, stage.replace("1584", "1583")),
        (stage+"1.000000", stage+"1.020001"), (stage+"1.000000", stage+"0.979999"),
        (stage+"1.000000", stage+"1.00000"), (stage+"1.000000", stage+"0.000000"),
        ("OBSERVED J", "OBSERVED B"), (SUCCESS, "FAIL"), (SUCCESS, SUCCESS+"\nextra"),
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
        raise AssertionError("accepted damaged stage log")
    print("Checked stage shares, ordering, totals and flags. Rejected", len(damaged), "damaged logs")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("log", nargs="?", type=Path)
    args = cli.parse_args()
    self_test()
    if args.log:
        assess(args.log.read_text(encoding="ascii"))
