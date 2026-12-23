"""Audit matched cached and phase-fingerprint screens on a T4."""

from collections import defaultdict
from decimal import Decimal as D
import re

from gfn_discovery_grid_receipt import CONTROL_BITS, WIDTH, control, duration, first_window
from gfn_discovery_grid_reference import WIDTH as SMALL
from gfn_discovery_parity_grid import SIZE


KERNELS = (("gate", 256, 17412), ("cached", 320, 32340), ("fingerprint", 320, 32756))
WARM = 3 << 57


def resources(lines, kernels=KERNELS):
    if next(lines, None) != "DEVICE Tesla T4 7.5":
        raise ValueError("Expected a Tesla T4")
    for name, threads, shared in kernels:
        row = next(lines, "").split()
        if len(row) != 7 or row[:3] != ["KERNEL", name, str(threads)]:
            raise ValueError(f"Missing {name} kernel report")
        regs, local, memory, active = map(int, row[3:])
        if not (0 < regs <= 255 and local >= 0 and shared <= memory < shared+128):
            raise ValueError(f"Invalid {name} kernel resources")
        registers = threads*((regs+7)//8*8)
        if not 0 < active <= min(1024//threads, 65536//memory, 65536//registers):
            raise ValueError(f"Impossible {name} occupancy")
        print(name, "registers, local and shared bytes, active blocks", regs, local, memory, active)


def group(lines, bits, start, length, arms, *, check_totals=None):
    """Match all keys and hits across methods, and confirmation counts within each method."""
    times = ([], [])
    checks = {}
    expected = None
    for arm in arms:
        row = next(lines, "").split()
        if len(row) != 13 or row[:5] != ["TRIAL", str(bits), str(start), str(length), str(arm)]:
            raise ValueError(f"Expected {bits}-bit window at {start}, arm {arm}")
        if not all(re.fullmatch(r"[0-9a-f]{16}", h) for h in row[9:12]):
            raise ValueError(f"Invalid fingerprint at {start}")
        masked, passed, count, hits = map(int, row[5:9])
        if not (0 < passed <= masked <= length and 0 <= hits <= count <= passed*SIZE**2):
            raise ValueError(f"Invalid screen counters at {start}")
        if checks.setdefault(arm, count) != count:
            raise ValueError(f"Repeat confirmation count changed at {start} for arm {arm}")
        pass_hash, hit_hash, key_hash = (int(h, 16) for h in row[9:12])
        common = masked, passed, hits, pass_hash, hit_hash, key_hash
        if expected is not None and common != expected:
            raise ValueError(f"Different screen counts or hashes at {start}")
        expected = common
        times[arm].append(duration(row[12]))

    if not times[0] or len(times[0]) != len(times[1]):
        raise ValueError(f"Incomplete pair at {start}")
    if length == SMALL:
        if bits not in CONTROL_BITS or start != 1 << (bits-23) or expected != control(bits):
            raise ValueError(f"Independent {bits}-bit audit failed")
        if bits != 41 and min(checks.values()) < 3:
            raise ValueError(f"Missing false lookup at {start}")
    elif length != WIDTH or hits or hit_hash or key_hash:
        raise ValueError(f"Unexpected full-window result at {start}")
    if check_totals is not None:
        for arm in (0, 1):
            check_totals[arm] += checks[arm]
    return (masked, passed, checks[1], hits, pass_hash, hit_hash, key_hash), times


def verify(report, run):
    """Score 16 distinct ABBA/BAAB windows after control and pass-set checks."""
    from gfn_discovery_fingerprint_t4 import windows

    if run not in (0, 1):
        raise ValueError("Invalid fingerprint run")
    return score(report, windows(run), KERNELS, group, "PASS FINGERPRINT")


def score(report, schedule, kernels, parse_group, success):
    """Use the same paired timing rule for the baseline and scaled trials."""
    if not __debug__:
        raise RuntimeError("Enable independent arithmetic checks")
    if report.get("trial_stderr"):
        raise ValueError("Unexpected trial stderr")
    lines = iter(report["trial"].splitlines())
    resources(lines, kernels)
    before_name, after_name = (item[0] for item in kernels[1:])
    orders = (before_name+"-first", after_name+"-first")
    label, value = next(lines, "").split()
    if label != "SETUP":
        raise ValueError("Missing setup time")
    setup = duration(value)
    elapsed = setup
    for bits in CONTROL_BITS:
        outcome, times = parse_group(lines, bits, 1 << (bits-23), SMALL, (0, 1))
        elapsed += times[0][0]+times[1][0]
        if bits == 41:
            print(f"Transfer masked, passed, {after_name} checks, hits, hit hash",
                  *outcome[:4], f"{outcome[5]:016x}")

    _, times = parse_group(lines, 81, WARM, WIDTH, (0, 1))
    warm = times[0][0], times[1][0]
    elapsed += sum(warm)
    if len(schedule) != 16 or len({start for _, start, _ in schedule} | {WARM}) != 17:
        raise ValueError("Expected 16 distinct scored windows outside warmup")
    totals = defaultdict(lambda: [D(0), D(0)])
    wins = 0
    peaks = [D(0), D(0)]
    counts = [0, 0]
    checks = [0, 0]
    for index, (bits, start, first) in enumerate(schedule):
        arms = (first, 1-first, 1-first, first)
        outcome, times = parse_group(lines, bits, start, WIDTH, arms, check_totals=checks)
        if index == 0 and (outcome[0], outcome[1], outcome[4]) != first_window(start):
            raise ValueError("Independent full-window gate mismatch")
        counts[0] += outcome[0]
        counts[1] += outcome[1]
        for repeat, pair in enumerate(zip(*times, strict=True)):
            wins += pair[1] < pair[0]
            # The second pair in every four-record window reverses the launch order.
            order = orders[first ^ repeat]
            for arm, seconds in enumerate(pair):
                elapsed += seconds
                peaks[arm] = max(peaks[arm], seconds)
                for key in ("all", f"width{bits}", f"half{index//8}", order, f"repeat{repeat}"):
                    totals[key][arm] += seconds

    label, value = next(lines, "").split()
    trial = D(str(report["trial_seconds"]))
    if label != "WALL" or not trial.is_finite() or not elapsed <= duration(value) <= trial:
        raise ValueError("Inconsistent trial wall time")
    if next(lines, None) != success or next(lines, None) is not None:
        raise ValueError("Incomplete or trailing fingerprint records")

    ratios = {key: after/before for key, (before, after) in totals.items()}
    ratio = ratios["all"]
    worst_width = max((key for key in ratios if key.startswith("width")), key=ratios.get)
    worst_half = max(("half0", "half1"), key=ratios.get)
    worst_order = max(orders, key=ratios.get)
    passed = ratio <= D(".95") and ratios[worst_half] < 1
    inclusive = tuple(max(a, b) for a, b in zip(peaks, warm, strict=True))
    print(f"Scored distinct positions, masked, passed, {before_name} and {after_name} checks",
          WIDTH*len(schedule), *counts, *checks)
    print("Setup, scored peaks, warm-inclusive peaks (seconds)", setup, *peaks, *inclusive)
    for key in sorted(totals):
        print(key, f"{before_name} and {after_name} seconds, fraction saved", *totals[key],
              round(1-ratios[key], 9))
    print(f"Worst {after_name}/{before_name} by order, width and half")
    for key in (worst_order, worst_width, worst_half):
        print(key, round(ratios[key], 9))
    print("Paired wins of 32, pass", wins, passed)
    return dict(setup=setup, peaks=tuple(peaks), inclusive=inclusive, totals=tuple(totals["all"]),
                ratio=ratio, passed=passed, ratios=ratios, checks=tuple(checks), wins=wins,
                worst_order=ratios[worst_order], worst_width=ratios[worst_width],
                worst_half=ratios[worst_half])


def self_test():
    """Vary cross-arm checks and damage individual records in both orderings."""
    start = 1 << 55
    prefix = f"TRIAL 78 {start} {WIDTH}"
    hashes = "1111111111111111 0000000000000000 0000000000000000"
    rows = [f"{prefix} {arm} 500 123 {count} 0 {hashes} 0.120000000"
            for arm, count in enumerate((17, 31))]
    for first in (0, 1):
        arms = (first, 1-first, 1-first, first)
        records = [rows[arm] for arm in arms]
        checks = [0, 0]
        outcome, times = group(iter(records), 78, start, WIDTH, arms, check_totals=checks)
        assert outcome[2] == 31 and checks == [17, 31] and list(map(len, times)) == [2, 2]
        for index in (2, 3):
            for field in (5, 6, 7, 8, 9, 10, 11, 12):
                changed = records.copy()
                fields = changed[index].split()
                fields[field] = "0.000000000" if field == 12 else f"{int(fields[field])+1:016d}"
                changed[index] = " ".join(fields)
                try:
                    group(iter(changed), 78, start, WIDTH, arms)
                except ValueError:
                    continue
                raise AssertionError(f"Accepted damage at {index}, field {field}")
    print("Synthetic fingerprint groups accepted 2, damaged groups rejected 32")


if __name__ == "__main__":
    self_test()
