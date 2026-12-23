"""Check the paired T4 fingerprint and fourth-power screens against integer references."""

from collections import defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, InvalidOperation
from functools import cache
from itertools import chain, islice
import re

from gfn_discovery_fingerprint_receipt import WARM, resources
from gfn_discovery_fingerprint_t4 import windows
from gfn_discovery_grid_receipt import CONTROL_BITS, WIDTH, control, duration, first_window
from gfn_discovery_grid_reference import WIDTH as SMALL, fold
from gfn_discovery_parity_grid import SIZE


KERNELS = (("gate", 256, 17412), ("fingerprint", 320, 32756),
           ("four_gate", 256, 17412), ("four_wave", 320, 32388))
ORDERS = ("fingerprint-first", "four-wave-first")
REFERENCE_MS = D("70.374079")
REFERENCE_SETUP = D("0.353919623")
# Per-arm exact comparisons, including false lookups, from the UBSan replay.
CONTROL_PROBES = ((6488, 472), (8, 6), (6, 11), (8, 10), (5, 6), (8, 4), (8, 4),
                  (10, 8), (12, 5), (6, 10), (6, 6), (8, 11), (8, 4), (6, 4))


@cache
def axes():
    from gfn_family_four_even import axes as original

    x, y = original()
    assert len(x) == len(y) == SIZE
    return list(x), list(y)


def location(bits, start, arm):
    if arm == 0:
        return bits, start
    if bits == 41:
        return 45, 1 << 20
    return bits+2, start


@cache
def expected_control(bits, arm):
    """The first arm has planted hits, the other uses the fivefold synthetic radix."""
    if arm == 0:
        return control(bits)
    from gfn_family_four_twist_host import SHALLOW, shallow
    from gfn_family_four_wave import expected_keys
    from gfn_family_square_host import passing

    _, start = location(bits, 1 << (bits-23), arm)
    masked, positions = passing(start, 24)
    x, y = axes()
    if bits == 41:
        assert start == SHALLOW
        hits = shallow(x, y)
        assert len(hits) == 461
    else:
        hits = []
    sample = positions[0]
    keys = expected_keys(x, y, sample)
    assert len(keys) == 2*SIZE and all(0 <= v < 1+(sample << 24) for v in keys)
    limbs = ((v >> shift) & ((1 << 29)-1) for v in keys for shift in (0, 29, 58))
    return masked, len(positions), len(hits), fold(positions), fold(chain.from_iterable(hits)), fold(limbs)


@cache
def expected_gate(start, arm):
    if arm == 0:
        return first_window(start)
    from gfn_family_square_host import passing

    blocks = [passing(t, 24) for t in range(start, start+WIDTH, SMALL)]
    return (sum(masked for masked, _ in blocks), sum(len(passes) for _, passes in blocks),
            fold(t for _, passes in blocks for t in passes))


def trial(lines, bits, start, length, arm):
    physical, origin = location(bits, start, arm)
    row = next(lines, "").split()
    if len(row) != 13 or row[:5] != ["TRIAL", str(physical), str(origin), str(length), str(arm)]:
        raise ValueError(f"Expected {physical}-bit window at {origin}, arm {arm}")
    if not all(re.fullmatch("[0-9a-f]{16}", value) for value in row[9:12]):
        raise ValueError(f"Invalid screen hash at {origin}")
    masked, passed, checks, hits = map(int, row[5:9])
    if not (0 < passed <= masked <= length and 0 <= hits <= checks <= passed*SIZE**2):
        raise ValueError(f"Invalid screen counts at {origin}")
    pass_hash, hit_hash, key_hash = (int(value, 16) for value in row[9:12])
    outcome = masked, passed, hits, pass_hash, hit_hash, key_hash
    return outcome, checks, duration(row[12])


def controls(lines):
    """Consume exactly 14 small pairs, leaving the warmup and scored rows to the caller."""
    if not __debug__:
        raise RuntimeError("Enable reference checks")
    elapsed = D(0)
    for bits, probes in zip(CONTROL_BITS, CONTROL_PROBES, strict=True):
        for arm in (0, 1):
            result, checks, seconds = trial(lines, bits, 1 << (bits-23), SMALL, arm)
            if result != expected_control(bits, arm):
                raise ValueError(f"Independent control mismatch for {bits=}, {arm=}")
            if checks != probes[arm]:
                raise ValueError(f"Serial probe count mismatch for {bits=}, {arm=}")
            elapsed += seconds
    return elapsed


def group(lines, bits, start, arms):
    """Only repeats of the same family must agree on all counters and hashes."""
    outcomes = {}
    times = ([], [])
    for arm in arms:
        result, checks, seconds = trial(lines, bits, start, WIDTH, arm)
        masked, passed, hits, pass_hash, hit_hash, key_hash = result
        if not checks:
            raise ValueError(f"No exact probes in full window at {start}, arm {arm}")
        if hits or hit_hash or key_hash:
            raise ValueError(f"Unexpected full-window hit or key digest at {start}")
        observation = masked, passed, pass_hash, checks
        if outcomes.setdefault(arm, observation) != observation:
            raise ValueError(f"Repeat mismatch at {start}, arm {arm}")
        times[arm].append(seconds)
    return outcomes, times


def timing(lines, name):
    fields = next(lines, "").split()
    if len(fields) != 2 or fields[0] != name:
        raise ValueError(f"Missing {name} duration")
    return duration(fields[1])


def verify(report, run):
    """Check a supervised report, charging the two different progressions per position."""
    if run not in (0, 1) or report.get("trial_stderr") or report.get("trial_exit", 0):
        raise ValueError("Invalid screen run or trial failure")
    lines = iter(report["trial"].splitlines())
    header = list(islice(lines, len(KERNELS)+1))
    resources(iter(header), KERNELS)
    active = tuple(int(row.split()[6]) for row in header[1:])
    local = tuple(int(row.split()[4]) for row in header[1:])
    two_blocks = min(active) >= 2
    setup = timing(lines, "SETUP")
    elapsed = setup+controls(lines)
    _, times = group(lines, 81, WARM, (0, 1))
    warm = times[0][0], times[1][0]
    elapsed += sum(warm)

    schedule = windows(8+run)
    if len(schedule) != 16 or len({start for _, start, _ in schedule} | {WARM}) != 17:
        raise ValueError("Expected 16 distinct scored windows outside warmup")
    totals = defaultdict(lambda: [D(0), D(0)])
    peaks = [D(0), D(0)]
    counts = [[0, 0, 0] for _ in range(2)]
    wins = 0
    for index, (bits, start, first) in enumerate(schedule):
        outcomes, times = group(lines, bits, start, (first, 1-first, 1-first, first))
        for arm in (0, 1):
            masked, passed, pass_hash, checks = outcomes[arm]
            if index == 0 and (masked, passed, pass_hash) != expected_gate(start, arm):
                raise ValueError(f"Independent full-window gate mismatch for arm {arm}")
            counts[arm][0] += masked
            counts[arm][1] += passed
            counts[arm][2] += checks
        for repeat, pair in enumerate(zip(*times, strict=True)):
            wins += pair[1] < pair[0]
            order = ORDERS[first ^ repeat]
            for arm, seconds in enumerate(pair):
                elapsed += seconds
                peaks[arm] = max(peaks[arm], seconds)
                for key in ("all", f"width{bits}", f"half{index//8}", order):
                    totals[key][arm] += seconds

    wall = timing(lines, "WALL")
    try:
        trial_seconds = D(str(report["trial_seconds"]))
    except (KeyError, InvalidOperation) as error:
        raise ValueError("Invalid trial duration") from error
    if not trial_seconds.is_finite() or not elapsed <= wall <= trial_seconds:
        raise ValueError("Inconsistent trial wall time")
    if next(lines, None) != "PASS FOUR WAVE" or next(lines, None) is not None:
        raise ValueError("Incomplete or trailing wave records")

    ratios = {key: after/before for key, (before, after) in totals.items()}
    worst_width = max(v for key, v in ratios.items() if key.startswith("width"))
    worst_half = max(ratios["half0"], ratios["half1"])
    worst_order = max(ratios[key] for key in ORDERS)
    peak_ms = 1000*peaks[1]
    inclusive = tuple(max(a, b) for a, b in zip(peaks, warm, strict=True))
    conservative = max(ratios["all"], worst_width, peak_ms/REFERENCE_MS, setup/REFERENCE_SETUP)
    print("Active blocks, local bytes, all >=2 blocks", active, local, two_blocks)
    print("Distinct positions per arm, masked, passes, checks", WIDTH*len(schedule), *counts)
    print("Setup, peaks, warm-inclusive peaks in seconds", setup, *peaks, *inclusive)
    print("Scored seconds, paired wins of 32", *totals["all"], wins)
    for key in sorted(ratios):
        print(key, "fourth/incumbent", round(ratios[key], 9))
    print("Worst width, half, order", worst_width, worst_half, worst_order)
    print("Conservative ratio, including warm peak sensitivity", conservative,
          max(conservative, 1000*inclusive[1]/REFERENCE_MS))
    return dict(setup=setup, peaks=tuple(peaks), peak_ms=peak_ms, inclusive=inclusive,
                active=active, local=local, two_blocks=two_blocks, totals=tuple(totals["all"]),
                wins=wins, checks=tuple(row[2] for row in counts), ratio=ratios["all"],
                ratios=ratios, worst_width=worst_width, worst_half=worst_half,
                worst_order=worst_order, conservative=conservative)


def self_test():
    """Exercise the entire parser on simulated rows without opening the arithmetic panels."""
    from unittest.mock import patch

    def small(bits, arm):
        hits = (6482, 461)[arm] if bits == 41 else (2, 0)[arm]
        return 1000+arm, 301+arm, hits, bits+arm, 109*hits, 107*bits+arm

    def full(start, arm):
        return 510000+arm, 155000+arm, start+arm

    def fields(outcome, checks, ms):
        mask, passes, hits, gate_hash, hit_hash, key_hash = outcome
        return (f"{mask} {passes} {checks} {hits} {gate_hash:016x} {hit_hash:016x} "
                f"{key_hash:016x} 0.{ms:03d}000000")

    def changed(rows, index, column, value):
        result = rows.copy()
        row = result[index].split()
        row[column] = value
        result[index] = " ".join(row)
        return result

    rejected = 0
    with (patch(__name__+".expected_control", small), patch(__name__+".expected_gate", full),
          redirect_stdout(None)):
        for run in (0, 1):
            rows = ["DEVICE Tesla T4 7.5"]
            for name, threads, shared in KERNELS:
                rows.append(f"KERNEL {name} {threads} 64 0 {shared} 2")
            rows.append("SETUP 0.300000000")
            for bits, probes in zip(CONTROL_BITS, CONTROL_PROBES, strict=True):
                for arm in (0, 1):
                    b = 45 if bits == 41 and arm else bits+2*arm
                    start = 1 << (b-23-2*arm)
                    outcome = small(bits, arm)
                    rows.append(f"TRIAL {b} {start} 8192 {arm} "+fields(outcome, probes[arm], 1))
            for arm in (0, 1):
                outcome = 500000, 150000, 0, 100+arm, 0, 0
                rows.append(f"TRIAL {81+2*arm} {WARM} {WIDTH} {arm} "+fields(outcome, 4, 110))
            first_scored = len(rows)
            for bits, start, first in windows(8+run):
                for order in (first, 1-first):
                    for arm in (order, 1-order):
                        mask, passed, digest = full(start, arm)
                        outcome = mask, passed, 0, digest, 0, 0
                        ms = 66+order+6*(bits == 71) if arm else 60
                        rows.append(f"TRIAL {bits+2*arm} {start} {WIDTH} {arm} "
                                    + fields(outcome, 11+arm, ms))
            rows.extend(["WALL 6.000000000", "PASS FOUR WAVE"])

            def check(records, **kwargs):
                return verify(dict(trial="\n".join(records), trial_seconds=7) | kwargs, run)

            score = check(rows)
            assert score["two_blocks"] and score["peak_ms"] == 73
            assert score["ratio"] == D(1070)/960
            assert score["worst_half"] == D(538)/480
            assert score["worst_order"] == D(1078)/960
            assert score["conservative"] == score["worst_width"] == D(145)/120
            assert check(changed(rows, 5, 1, "0.600000000"))["conservative"] == D(".6")/REFERENCE_SETUP
            assert not check(changed(rows, 4, 6, "1"))["two_blocks"]
            arm_one = first_scored+int(windows(8+run)[0][2] == 0)
            assert check(changed(rows, arm_one, 12, "0.120000000"))["conservative"] == 120/REFERENCE_MS

            bad = [rows[:-1], rows+["unreported"], rows[1:], rows[:6]+rows[7:],
                   changed(rows, 3, 5, "17411"), changed(rows, 4, 6, "3"),
                   changed(rows, 5, 1, "0.1"), changed(rows, -2, 1, "7.100000000"),
                   changed(rows, -2, 1, "0.100000000"), changed(rows, 8, 7, "2"),
                   changed(rows, 7, 1, "43"), changed(rows, 7, 2, str(1 << 18))]
            for index in range(6, first_scored):
                bad.append(changed(rows, index, 11, "ffffffffffffffff"))
                probes = int(rows[index].split()[7])
                bad.append(changed(rows, index, 7, str(probes+1) if index < first_scored-2 else "0"))
            for index in (first_scored+2, first_scored+3):
                for column in range(1, 13):
                    entry = rows[index].split()[column]
                    if column == 12:
                        value = "0.000000000"
                    elif column >= 9:
                        value = "ffffffffffffffff"
                    else:
                        value = str(int(entry)+1)
                    bad.append(changed(rows, index, column, value))
            for i, j in ((0, 3), (1, 2)):
                altered = changed(rows, first_scored+i, 9, "1111111111111111")
                bad.append(changed(altered, first_scored+j, 9, "1111111111111111"))
                skipped = changed(rows, first_scored+i, 7, "0")
                bad.append(changed(skipped, first_scored+j, 7, "0"))
            for records in bad:
                try:
                    check(records)
                except ValueError:
                    rejected += 1
                    continue
                raise AssertionError("Accepted damaged screen receipt")
    print("Simulated screen schedules checked 2, damaged receipts rejected", rejected)


if __name__ == "__main__":
    self_test()
