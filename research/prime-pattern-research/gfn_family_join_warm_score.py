"""Verify the preheated mixed T4 timing log against both arithmetic references."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re

from gfn_discovery_rotated_receipt import Sample, SUCCESS, ratios, times, totals
from gfn_family_four_timing_score import ORDERS, rounded
from gfn_family_join_warm_control import EXPECTED


OFFSETS = (29, 29, 1613, 1613, 3197, 3197, 4781, 4781)
THREES = (800, 800, 812, 812, 801, 801, 800, 800)
STEPS = 1584
SCORED = range(2, 8)
ENDS = (28, 1612, 3196, 4780, 6364)


def _read(output):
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
    preheat, = times(next(lines, ""), "PREHEAT B 6364", 1)
    rows, sensors = {}, []
    earliest = sum(setup.values())+preheat
    for r, order in enumerate(ORDERS):
        draw, = times(next(lines, ""), f"DRAW {r}", 1)
        earliest += draw
        for slot in range(3):
            match = re.fullmatch(rf"SENSOR {r} {slot} ([0-9]{{1,4}}) ([0-9]{{1,3}})",
                                 next(lines, ""))
            if not match or not 0 < int(match[1]) <= 3000 or not 0 < int(match[2]) <= 120:
                raise ValueError(f"invalid sensor {r} {slot}")
            sensors.append((int(match[1]), int(match[2])))
            if slot == 2:
                break
            arm = order[slot]
            label = f"TIMED {r} {arm} {OFFSETS[r]} {STEPS} {THREES[r]}"
            row = Sample(*times(next(lines, ""), label, 6), draw)
            # The printed midpoints, half-widths and intervening durations
            # allow up to four nanoseconds of rounding between adjacent rows.
            if row.midpoint-row.wall/2 < earliest+row.refresh-D(".000004"):
                raise ValueError(f"overlapping timing records at {r} {arm}")
            earliest = row.midpoint+row.wall/2+row.publish+row.restore
            rows[r, arm] = row

    # The warm image is unique. Each subsequent image has two fresh draws.
    for line, step in zip(EXPECTED, ENDS, strict=True):
        if not re.fullmatch(rf"CANONICAL {step} [0-9a-f]{{64}} [0-9a-f]{{64}}", line):
            raise ValueError("invalid archived control")
        expect(line)
        if step != 28:
            expect(line)
    expect("VERIFIED B -1 28 2097152")
    for r, offset in enumerate(OFFSETS):
        expect(f"VERIFIED B {r} {offset+STEPS-1} 2097152")
    # The B digests originate in this experiment. Require agreement between
    # redraws and distinct low and high images at all five ordinary checks.
    canonical = []
    halves = set()
    for step in ENDS:
        line = next(lines, "")
        match = re.fullmatch(rf"CANONICAL B {step} ([0-9a-f]{{64}}) ([0-9a-f]{{64}})", line)
        if not match:
            raise ValueError(f"invalid B canonical image at {step}")
        canonical.append(line)
        halves.update(match.groups())
        if step != 28:
            expect(line)
    if len(halves) != 2*len(ENDS):
        raise ValueError("repeated B half image")
    expect(SUCCESS)
    if next(lines, None) is not None:
        raise ValueError("trailing trial output")
    return rows, setup, sensors, preheat, tuple(canonical)


def parse(output):
    """Return the timing rows, setup and sensors after checking the entire log."""
    rows, setup, sensors, _, _ = _read(output)
    return rows, setup, sensors


def mixed(rows):
    costs = totals(rows, SCORED)
    pooled = ratios(costs)
    steps = len(SCORED)*STEPS
    print("Scored steps per arm", steps, "pooled B/K", *rounded(pooled))
    rates = {}
    for arm in "KB":
        rates[arm] = tuple(x/steps for x in costs[arm])
        print(arm, "scored ms", *costs[arm], "ms per step", *rounded(rates[arm]))

    orders, intervals = {}, {}
    for order in ("KB", "BK"):
        selected = [r for r in SCORED if ORDERS[r] == order]
        orders[order] = ratios(totals(rows, selected))
        print(order, "B/K", *rounded(orders[order]))
    for r in (2, 4, 6):
        intervals[OFFSETS[r]] = ratios(totals(rows, (r, r+1)))
        print("Both draws at", OFFSETS[r], "B/K", *rounded(intervals[OFFSETS[r]]))

    early, late = totals(rows, SCORED[:3]), totals(rows, SCORED[3:])
    drift = {}
    for arm in "KB":
        drift[arm] = tuple(y/x-1 for x, y in zip(early[arm], late[arm], strict=True))
        print(arm, "second vs first half drift %", *rounded(100*x for x in drift[arm]))
    worst = max(pooled[:2])
    adverse = max(max(value[:2]) for value in orders.values())
    peak = max(max(rows[r, "B"].gpu, rows[r, "B"].wall) for r in SCORED)/STEPS
    print("Worse pooled clock ratio, worse order ratio, peak B ms per step",
          *rounded((worst, adverse, peak)))
    return dict(costs=costs, ratios=pooled, rates=rates, orders=orders, intervals=intervals,
                drift=drift, worst=worst, adverse=adverse, peak=peak)


def assess(output):
    with localcontext(prec=50):
        rows, setup, sensors, preheat, canonical = _read(output)
        print("Verified nine archived K images and nine ordinary B comparisons")
        print("K setup, B setup and B reference preheat ms", setup["K"], setup["B"], preheat)
        for name, readings in (("Warmup", sensors[:6]), ("Scored", sensors[6:])):
            mhz, temps = zip(*readings, strict=True)
            print(name, "SM MHz and Celsius ranges", min(mhz), max(mhz), min(temps), max(temps))
        peaks = {}
        for arm in "KB":
            values = [rows[r, arm] for r in range(len(ORDERS))]
            peaks[arm] = (max(x.draw for x in values), max(x.refresh for x in values),
                          max(x.publish for x in values), max(x.restore for x in values),
                          max(x.draw+x.refresh for x in values))
            print(arm, "peak draw, refresh, publish, restore, draw + refresh ms", *peaks[arm])
        print("Clock columns are GPU, host, host with draw + refresh + publish + restore")
        pairs = []
        for r, order in enumerate(ORDERS):
            pairs.append(ratios(totals(rows, (r,))))
            print("Warmup" if r < 2 else "Scored", r, order, "B/K", *rounded(pairs[-1]))
        phase = mixed(rows)
        full = {arm: phase["costs"][arm][2]+setup[arm] for arm in "KB"}
        print("All scored including boundaries and setup B/K", round(full["B"]/full["K"], 9))
        cold = min(temp for _, temp in sensors[6:]) < 74
        unstable = any(abs(x) > D(".02") for values in phase["drift"].values() for x in values[:2])
        print("Scored below 74 C", cold, "GPU or host half drift above 2%", unstable)
        return dict(setup=setup, peaks=peaks, pairs=pairs, sensors=sensors, preheat=preheat,
                    cold=cold, unstable=unstable, canonical=canonical, phases={"mixed": phase},
                    primary=dict(phase, full=full))


def fixture(late_gpu=0, late_host=0):
    """A slower warmup and opposite order effects exercise the scoring boundaries."""
    lines = ["SETUP K 17.000000", "SETUP B 19.000000", "WARM K 28", "WARM B 28",
             "FAULTS K 24", "FAULTS B 24", "PREHEAT B 6364 1000.000000"]
    now = 1036
    for r, order in enumerate(ORDERS):
        lines.append(f"DRAW {r} 2.000000")
        now += 2
        for slot, arm in enumerate(order):
            lines.append(f"SENSOR {r} {slot} 855 74")
            gpu, host, restore = 100, 102, 5
            if arm == "B":
                gpu = 150 if r < 2 else 97+6*slot
                host, restore = gpu+2, 9
                if r == 7:
                    gpu += late_gpu
                    host += late_host
            midpoint = now+3+host/2
            lines.append(f"TIMED {r} {arm} {OFFSETS[r]} {STEPS} {THREES[r]} "
                         f"{gpu:.6f} {host:.6f} {midpoint:.6f} 3.000000 4.000000 {restore:.6f}")
            now += 3+host+4+restore
        lines.append(f"SENSOR {r} 2 885 75")
    lines.extend(EXPECTED[i] for i in (0, 1, 1, 2, 2, 3, 3, 4, 4))
    for r, end in enumerate((28, 1612, 1612, 3196, 3196, 4780, 4780, 6364, 6364), -1):
        lines.append(f"VERIFIED B {r} {end} 2097152")
    for end in (28, 1612, 1612, 3196, 3196, 4780, 4780, 6364, 6364):
        lines.append(f"CANONICAL B {end} {end:064x} {end+1:064x}")
    return "\n".join([*lines, SUCCESS, ""])


def self_test():
    if not __debug__:
        raise RuntimeError("enable synthetic receipt checks")
    log = fixture()
    changes = [
        ("SETUP B", "SETUP K"), ("WARM K 28", "WARM K 29"), ("FAULTS B 24", "FAULTS B 23"),
        ("PREHEAT B", "PREHEAT K"), ("6364 1000", "6363 1000"), ("6364 1000", "6364 1001"),
        ("DRAW 1", "DRAW 0"), ("SENSOR 4 1", "SENSOR 4 2"), ("855 74", "0 74"),
        ("885 75", "885 121"), ("TIMED 6 B", "TIMED 6 K"), ("TIMED 7 K", "TIMED 7 B"),
        ("1584 800", "1584 762"), ("1584 812", "1584 763"), ("1584 801", "1584 800"),
        ("6 B 4781", "6 B 3197"), ("7 K 4781 1584", "7 K 4781 1537"),
        ("100.000000", "nan"), ("102.000000", "-1.000000"), ("1092.000000", "1091.000000"),
        ("SETUP B 19", "SETUP B 20"), ("4.000000 5.000000", "4.000000 6.000000"),
        ("DRAW 3 2", "DRAW 3 3"), (SUCCESS, "FAIL"), (SUCCESS, SUCCESS+"\ntrailing"),
        (f"{28:064x}", f"{29:064x}"), (f"{28:064x}", f"{1612:064x}"),
        (f"{29:064x}", f"{29:064X}"), ("CANONICAL B 28", "CANONICAL B 29"),
    ]
    bad = []
    for old, new in changes:
        assert old in log
        bad.append(log.replace(old, new, 1))
    lines = log.splitlines()
    for i, line in enumerate(lines):
        if line.startswith("CANONICAL B 28 "):
            bad.append(log.replace(line+"\n", ""))
        elif line.startswith("CANONICAL "):
            for field in (-2, -1):
                words = line.split()
                words[field] = ("1" if words[field][0] == "0" else "0")+words[field][1:]
                bad.append("\n".join(lines[:i]+[" ".join(words)]+lines[i+1:]))
        if line.startswith("VERIFIED B "):
            bad.append(log.replace(line, line[:-1]+"1"))
    with redirect_stdout(None):
        result = assess(log)
        assert result == assess(log.rstrip())
        assert len(result["canonical"]) == 5 and len(parse(log)[0]) == 16
        phase = result["phases"]["mixed"]
        assert result["preheat"] == 1000 and result["peaks"]["B"] == (2, 3, 4, 9, 5)
        assert phase["costs"] == {"K": (600, 612, 696), "B": (600, 612, 720)}
        assert result["primary"]["full"] == {"K": 713, "B": 739}
        assert phase["adverse"] == D("1.03") and phase["worst"] == 1
        assert phase["orders"]["BK"][0] == D(".97")
        assert set(phase["intervals"]) == {1613, 3197, 4781}
        assert all(pair[:2] == (1, 1) for pair in phase["intervals"].values())
        assert abs(phase["peak"]*STEPS-105) < D("1e-20")
        assert not result["cold"] and not result["unstable"]
        assert not assess(log.replace("SENSOR 1 2 885 75", "SENSOR 1 2 885 73"))["cold"]
        assert assess(log.replace("SENSOR 7 2 885 75", "SENSOR 7 2 885 73"))["cold"]
        assert assess(fixture(late_gpu=13))["unstable"]
        assert assess(fixture(late_host=13))["unstable"]
        for damaged in bad:
            try:
                assess(damaged)
            except ValueError:
                continue
            raise AssertionError("accepted damaged mixed receipt")
    print("Checked mixed ordering, preheat, drift and sensors. Rejected", len(bad), "damaged logs")


if __name__ == "__main__":
    self_test()
