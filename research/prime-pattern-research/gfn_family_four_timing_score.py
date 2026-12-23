"""Validate and score the eight-pair fourth-power arithmetic experiment offline."""
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re

from gfn_discovery_rotated_receipt import Sample, SUCCESS, ratios, times, totals


ORDERS = ("KB", "BK", "BK", "KB", "KB", "BK", "BK", "KB")
OFFSETS = (29, 29, 1613, 1613, 3197, 3197, 3197, 3197)
STEPS = (1584,)*4 + (1537,)*4
THREES = (800, 800, 812, 812, 0, 0, 0, 0)
PHASES = {"mixed": (2, 3), "plain": (4, 5, 6, 7)}
LIMITS = {"one_percent": D("1.00966778328"), "reference": D("1.0204383939")}
# Eligible mixed and plain tariffs from gfn_family_distinct.py and the K trial.
RATES = {"mixed": D("5.269105334318"), "plain": D("5.350468649519841")}


def parse(output):
    """Check the paired schedule, steady clock and all independent ordinary comparisons."""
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
            label = f"TIMED {r} {arm} {OFFSETS[r]} {STEPS[r]} {THREES[r]}"
            row = Sample(*times(next(lines, ""), label, 6), draw)
            # Each of two midpoints, two half-widths and four separating
            # durations was printed to the nearest nanosecond.
            if row.midpoint-row.wall/2 < earliest+row.refresh-D(".000004"):
                raise ValueError(f"overlapping timing records at {r} {arm}")
            earliest = row.midpoint+row.wall/2+row.publish+row.restore
            rows[r, arm] = row
    for arm in "KB":
        expect(f"VERIFIED {arm} -1 28 2097152")
        for r, (start, length) in enumerate(zip(OFFSETS, STEPS, strict=True)):
            expect(f"VERIFIED {arm} {r} {start+length-1} 2097152")
    expect(SUCCESS)
    if next(lines, None) is not None:
        raise ValueError("trailing trial output")
    return rows, setup, sensors


def rounded(values):
    return tuple(round(x, 9) for x in values)


def group(rows, rounds, name):
    costs = totals(rows, rounds)
    pooled = ratios(costs)
    length = sum(STEPS[r] for r in rounds)
    rates = {arm: tuple(x/length for x in costs[arm]) for arm in "KB"}
    print(name, "steps per arm", length, "pooled B/K", *rounded(pooled))
    for arm in "KB":
        print(name, arm, "ms", *costs[arm], "ms per step", *rounded(rates[arm]))
    orders = {}
    for order in ("KB", "BK"):
        selected = [r for r in rounds if ORDERS[r] == order]
        orders[order] = ratios(totals(rows, selected))
        print(name, order, "B/K", *rounded(orders[order]))
    return dict(costs=costs, ratios=pooled, orders=orders, rates=rates)


def phase(rows, rounds, name):
    stats = group(rows, rounds, name)
    middle = len(rounds)//2
    early = totals(rows, rounds[:middle])
    late = totals(rows, rounds[middle:])
    drift = {}
    for arm in "KB":
        drift[arm] = tuple(y/x-1 for x,y in zip(early[arm], late[arm], strict=True))
        print(name, arm, "second vs first half drift %", *rounded(100*x for x in drift[arm]))
    worst = max(stats["ratios"][:2])
    peak = max(max(rows[r,"B"].gpu, rows[r,"B"].wall)/STEPS[r] for r in rounds)
    absolute = max(stats["rates"]["B"][:2])
    adverse = max(max(pair[:2]) for pair in stats["orders"].values())
    print(name, "worse pooled clock ratio, worse order ratio, absolute B peak ms/step",
          *rounded((worst, adverse, peak)))
    for label, limit in LIMITS.items():
        threshold = RATES[name]*limit
        print(name, label, "ms/step ceiling", round(threshold, 9),
              "within relative, absolute pooled, absolute peak",
              worst <= limit, absolute <= threshold, peak <= threshold)
    return dict(stats, drift=drift, worst=worst, peak=peak, adverse=adverse)


def width_reserve(mixed, plain, setup, fees):
    """Conditional sensitivity at fixed 84.375-bit quotas and nominal yield.

    Add only positive reserves to the published 0.90% surcharge bill. A common
    upper charge per job preserves the original price order and packing debit.
    """
    base, raw = D("1.009"), D("5.451383687508")
    slow = max(D(0), mixed-base, plain-base)
    changes = [D(0)]
    for spans in (316, 317):
        for shift in range(2, 27, 4):
            m = (spans-2*shift)*1_047_024
            p = (2*shift-1)*1_048_234
            change = m*RATES["mixed"]*(mixed-base) + p*RATES["plain"]*(plain-base)
            changes.append(change + (333_190_935-m-p)*raw*slow)
    jobs, repeats = 1_550_678, D("1.05")*3_089_169
    # A full reserve per possible boundary, even on the short final span.
    _, _, publish, restore, redraw = fees
    excess = 683*max(0, redraw-D("34.324597")) + 684*max(0, publish-D("12.853344"))
    excess += max(0, restore-D("160.2131"))
    extra = (318*jobs+repeats)*excess + (jobs+repeats)*max(0, setup-D("204.122262"))
    extra += jobs*max(changes) + repeats*1_048_576*raw*slow
    # The base quote is rounded up. Allow one further whole second for
    # repricing the total primary arithmetic when a positive charge is added.
    if extra > 0:
        extra += 1000
    return D("92497.833399") + extra/31_557_600_000


def assess(output: str):
    """Return phase-specific timing evidence, keeping warmups outside scoring."""
    with localcontext() as context:
        context.prec = 50
        rows, setup, sensors = parse(output)
        print("Verified 18 ordinary endpoints. K and B setup ms", setup["K"], setup["B"])
        for name, readings in (("warm", sensors[:6]), ("scored mixed", sensors[6:12]),
                               ("scored plain", sensors[12:])):
            mhz, temperatures = zip(*readings, strict=True)
            print(name, "SM MHz, Celsius", min(mhz), max(mhz), min(temperatures), max(temperatures))
        peaks = {}
        for arm in "KB":
            arm_rows = [rows[r, arm] for r in range(8)]
            peaks[arm] = (max(x.draw for x in arm_rows), max(x.refresh for x in arm_rows),
                          max(x.publish for x in arm_rows), max(x.restore for x in arm_rows),
                          max(x.draw+x.refresh for x in arm_rows))
            print(arm, "peak draw, refresh, publish, restore, draw + refresh ms", *peaks[arm])
        print("Clock columns: GPU, host, host with draw + refresh + publish + restore")
        pairs = []
        for r, order in enumerate(ORDERS):
            pairs.append(ratios(totals(rows, [r])))
            print("Warmup" if r < 2 else "Scored", r, order, "B/K", *rounded(pairs[-1]))
        phases = {name: phase(rows, rounds, name) for name, rounds in PHASES.items()}
        primary = group(rows, range(2, 8), "all scored")
        full = {arm: primary["costs"][arm][2]+setup[arm] for arm in "KB"}
        print("All scored including boundaries and setup B/K", round(full["B"]/full["K"], 9))
        worst = tuple(stats["worst"] for stats in phases.values())
        within = {name: max(worst) <= limit for name,limit in LIMITS.items()}
        cold = min(t for _,t in sensors[6:]) < 74
        unstable = any(abs(x) > D(".02") for stats in phases.values()
                       for values in stats["drift"].values() for x in values[:2])
        print("Primary worse B/K mixed, plain", *rounded(worst), "within width limits", within)
        print("Postwarm below 74 C", cold, "within-phase GPU or host drift above 2%", unstable)
        adverse = [max(p["adverse"], p["peak"]/RATES[name]) for name,p in phases.items()]
        years = {name: width_reserve(*factors, setup["B"], peaks["B"])
                 for name, factors in (("pooled", worst), ("order_and_peak", adverse))}
        print("Conditional width plan T4-years at fixed 0.90% floor with excess reserves",
              {k: round(v, 6) for k,v in years.items()})
        return dict(setup=setup, peaks=peaks, pairs=pairs, sensors=sensors, cold=cold,
                    unstable=unstable, phases=phases, within_margin=within, years=years,
                    primary=dict(primary, full=full, worst=worst))


def fixture(mixed=100, plain=100):
    """Build a chronological eight-pair receipt without a device or archived data."""
    lines = ["SETUP K 17.000000", "SETUP B 19.000000", "WARM K 28", "WARM B 28",
             "FAULTS K 24", "FAULTS B 24"]
    now = 36
    for r, order in enumerate(ORDERS):
        lines.append(f"DRAW {r} 2.000000")
        now += 2
        for slot, arm in enumerate(order):
            lines.append(f"SENSOR {r} {slot} 855 75")
            gpu = 100
            if arm == "B":
                gpu = (150, 150, mixed, mixed, plain, plain, plain, plain)[r]
            host = gpu+2
            restore = 5 if arm == "K" else 9
            midpoint = now+3+host/2
            lines.append(f"TIMED {r} {arm} {OFFSETS[r]} {STEPS[r]} {THREES[r]} "
                         f"{gpu:.6f} {host:.6f} {midpoint:.6f} 3.000000 4.000000 {restore:.6f}")
            now += 3+host+4+restore
        lines.append(f"SENSOR {r} 2 885 77")
    for arm in "KB":
        for r, end in enumerate((28, 1612, 1612, 3196, 3196, 4733, 4733, 4733, 4733), -1):
            lines.append(f"VERIFIED {arm} {r} {end} 2097152")
    return "\n".join([*lines, SUCCESS, ""])


def self_test():
    if not __debug__:
        raise RuntimeError("enable synthetic receipt checks")
    log = fixture()
    damage = [
        ("SETUP B", "SETUP K"), ("WARM K 28", "WARM K 29"), ("FAULTS B 24", "FAULTS B 23"),
        ("DRAW 1", "DRAW 0"), ("SENSOR 4 1", "SENSOR 4 2"), ("855 75", "0 75"),
        ("885 77", "885 121"), ("TIMED 6 B", "TIMED 6 K"), ("TIMED 7 K", "TIMED 7 B"),
        ("1584 800", "1584 762"), ("1584 812", "1584 763"), ("1537 0", "1537 1"),
        ("6 B 3197", "6 B 4781"), ("7 K 3197 1537", "7 K 3197 1584"),
        ("100.000000", "nan"), ("102.000000", "-1.000000"), ("92.000000", "91.000000"),
        ("SETUP B 19", "SETUP B 20"), ("4.000000 5.000000", "4.000000 6.000000"),
        ("DRAW 3 2", "DRAW 3 3"), (SUCCESS, "FAIL"), (SUCCESS, SUCCESS+"\ntrailing"),
    ]
    damage.extend((line, line[:-1]+"1") for line in log.splitlines() if line.startswith("VERIFIED "))
    with redirect_stdout(None):
        result = assess(log)
        assert result == assess(log.rstrip())
        assert result["primary"]["costs"] == {"K": (600, 612, 696), "B": (600, 612, 720)}
        assert result["primary"]["full"] == {"K": 713, "B": 739}
        assert result["primary"]["worst"] == (1, 1) and all(result["within_margin"].values())
        assert not result["cold"] and not result["unstable"]
        assert result["years"]["pooled"] == D("92497.833399")
        hidden = assess(fixture(104, 98))
        assert hidden["primary"]["ratios"][:2] == (1, 1)
        assert not any(hidden["within_margin"].values())
        assert hidden["years"]["pooled"] > D("93490.705158")
        plain = assess(fixture(100, 102))
        assert plain["within_margin"] == dict(one_percent=False, reference=True)
        cold = assess(log.replace("SENSOR 7 2 885 77", "SENSOR 7 2 885 73"))
        assert cold["cold"] and not cold["unstable"]
        drift = assess(log.replace("TIMED 7 B 3197 1537 0 100.", "TIMED 7 B 3197 1537 0 105."))
        assert drift["unstable"] and drift["phases"]["plain"]["orders"]["KB"][0] == D("1.025")
        for old, new in damage:
            assert old in log
            try:
                assess(log.replace(old, new, 1))
            except ValueError:
                continue
            raise AssertionError("accepted damaged receipt: "+old)
    print("Eight-pair scorer checked phase, order, boundaries, drift and sensors. Rejected", len(damage))


if __name__ == "__main__":
    self_test()
