"""Verify and score a paired T4 trial of the incumbent and two fourth-power screens."""

from collections import defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, InvalidOperation
from itertools import islice
import re

import gfn_family_four_wave_receipt as wave


KERNELS = (*wave.KERNELS, ("grouped", 320, 32388))
ARMS = (0, 1, 2)
NAMES = ("incumbent", "159", "grouped")


def group(lines, bits, start, length, order):
    """Check every probe count and digest within each family, including redraws."""
    observations = {}
    times = [[] for _ in ARMS]
    for arm in order:
        result, probes, seconds = wave.trial(lines, bits, start, length, arm)
        family = 0 if arm == 0 else 1
        if observations.setdefault(family, (result, probes)) != (result, probes):
            raise ValueError(f"Screen results disagree at {start}, arm {arm}")
        if length == wave.WIDTH:
            _, _, hits, _, hit_hash, key_hash = result
            if not probes or hits or hit_hash or key_hash:
                raise ValueError(f"Invalid full-window result at {start}, arm {arm}")
        times[arm].append(seconds)
    return observations, times


def controls(lines):
    elapsed = D(0)
    for bits, probes in zip(wave.CONTROL_BITS, wave.CONTROL_PROBES, strict=True):
        results, times = group(lines, bits, 1 << (bits-23), wave.SMALL, ARMS)
        for family in (0, 1):
            if results[family] != (wave.expected_control(bits, family), probes[family]):
                raise ValueError(f"Independent control mismatch at {bits} bits, family {family}")
        elapsed += sum(arm[0] for arm in times)
    return elapsed


def sensor(lines, index, slot):
    match = re.fullmatch(rf"SENSOR {index} {slot} ([0-9]{{1,4}}) ([0-9]{{1,3}})", next(lines, ""))
    if not match or not 1 <= int(match[1]) <= 3000 or not 1 <= int(match[2]) <= 120:
        raise ValueError(f"Invalid sensor for window {index}, slot {slot}")
    return int(match[1]), int(match[2])


def verify(report, run):
    """Score the two triples at each window in their actual relative launch orders."""
    if not __debug__:
        raise RuntimeError("Enable independent arithmetic checks")
    if run not in (0, 1) or report.get("trial_stderr") or report.get("trial_exit", 0):
        raise ValueError("Invalid screen run or trial failure")
    if not isinstance(report.get("trial"), str):
        raise ValueError("Missing trial output")
    lines = iter(report["trial"].splitlines())
    header = list(islice(lines, len(KERNELS)+1))
    wave.resources(iter(header), KERNELS)
    # Allow the same compiler padding as in the original 159-power kernel.
    if header[-1].split()[5] != header[-2].split()[5]:
        raise ValueError("Fourth-power shared memory footprints differ")
    active = tuple(int(row.split()[6]) for row in header[1:])
    local = tuple(int(row.split()[4]) for row in header[1:])
    two_blocks = min(active) >= 2
    setup = wave.timing(lines, "SETUP")
    elapsed = setup + controls(lines)
    _, times = group(lines, 81, wave.WARM, wave.WIDTH, ARMS)
    warm = tuple(arm[0] for arm in times)
    elapsed += sum(warm)

    schedule = wave.windows(8+run)
    if len(schedule) != 16 or len({start for _, start, _ in schedule} | {wave.WARM}) != 17:
        raise ValueError("Expected 16 distinct scored windows outside warmup")
    totals = defaultdict(lambda: [D(0)]*3)
    peaks = [D(0)]*3
    wins = [0, 0]
    counts = [[0, 0, 0] for _ in ARMS]
    sensors = []
    for index, (bits, start, first) in enumerate(schedule):
        u, v = (1, 2) if index % 4 < 2 else (2, 1)
        forward = (0, u, v) if first == 0 else (u, v, 0)
        reverse = forward[::-1]
        sensors.append(sensor(lines, index, 0))
        results, times = group(lines, bits, start, wave.WIDTH, forward+reverse)
        sensors.append(sensor(lines, index, 1))
        for arm, family in zip(ARMS, (0, 1, 1), strict=True):
            (masked, passed, _, pass_hash, _, _), probes = results[family]
            if index == 0 and (masked, passed, pass_hash) != wave.expected_gate(start, family):
                raise ValueError(f"Independent full-window gate mismatch for arm {arm}")
            counts[arm][0] += masked
            counts[arm][1] += passed
            counts[arm][2] += probes
        for order, triple in zip((forward, reverse), zip(*times, strict=True), strict=True):
            elapsed += sum(triple)
            relative = "159-first" if order.index(1) < order.index(2) else "grouped-first"
            for arm, seconds in enumerate(triple):
                peaks[arm] = max(peaks[arm], seconds)
                for key in ("all", f"width{bits}", f"half{index//8}", relative):
                    totals[key][arm] += seconds
            for baseline in (0, 1):
                wins[baseline] += triple[2] < triple[baseline]

    wall = wave.timing(lines, "WALL")
    try:
        trial_seconds = D(str(report["trial_seconds"]))
    except (KeyError, InvalidOperation) as error:
        raise ValueError("Invalid trial duration") from error
    if not trial_seconds.is_finite() or not elapsed <= wall <= trial_seconds:
        raise ValueError("Inconsistent three-arm wall time")
    if next(lines, None) != "PASS FOUR TRIO" or next(lines, None) is not None:
        raise ValueError("Incomplete or trailing trio records")

    ratios = {key: grouped/prior for key, (_, prior, grouped) in totals.items()}
    ratio = totals["all"][2]/totals["all"][0]
    worst_width = max(row[2]/row[0] for key, row in totals.items() if key.startswith("width"))
    peak_ms = 1000*peaks[2]
    conservative = max(ratio, worst_width, peak_ms/wave.REFERENCE_MS, setup/wave.REFERENCE_SETUP)
    inclusive = tuple(max(a, b) for a, b in zip(peaks, warm, strict=True))
    mhz, temperatures = zip(*sensors, strict=True)
    cold = min(temperatures) < 74
    print("Sensor MHz and Celsius ranges, any below 74 C", min(mhz), max(mhz),
          min(temperatures), max(temperatures), cold)
    print("Active blocks, local bytes, all >=2 blocks", active, local, two_blocks)
    print("Arms", *NAMES)
    print("Distinct positions per arm, masked, passes, probes", wave.WIDTH*len(schedule), *counts)
    print("Setup, peaks, warm-inclusive peaks in seconds", setup, *peaks, *inclusive)
    print("Scored seconds", *totals["all"])
    print("Grouped wins of 32 against incumbent and 159", *wins)
    for key in sorted(ratios):
        print(key, "grouped/159", round(ratios[key], 9))
    print("Grouped/incumbent pooled, worst width, conservative", ratio, worst_width, conservative)
    print("Conservative including warm peak", max(conservative, 1000*inclusive[2]/wave.REFERENCE_MS))
    return dict(conservative=conservative, ratio=ratio, gain=1-ratios["all"], two_blocks=two_blocks,
                ratios=ratios, worst_width=worst_width, totals=tuple(totals["all"]), wins=tuple(wins),
                setup=setup, peaks=tuple(peaks), peak_ms=peak_ms, inclusive=inclusive,
                active=active, local=local, checks=tuple(row[2] for row in counts),
                sensors=tuple(sensors), cold=cold)


def self_test():
    """Use synthetic gate and key references on both schedules, without arithmetic panels."""
    from unittest.mock import patch

    def small(bits, family):
        hits = (6482, 461)[family] if bits == 41 else (2, 0)[family]
        return 1000+family, 301+family, hits, bits+family, 109*hits, 107*bits+family

    def full(start, family):
        return 510000+family, 155000+family, start+family

    def row(bits, start, length, arm, result, probes, ms):
        physical, origin = wave.location(bits, start, arm)
        masked, passed, hits, gate_hash, hit_hash, key_hash = result
        return (f"TRIAL {physical} {origin} {length} {arm} {masked} {passed} {probes} {hits} "
                f"{gate_hash:016x} {hit_hash:016x} {key_hash:016x} 0.{ms:03d}000000")

    def changed(records, index, column, value):
        altered = records.copy()
        fields = altered[index].split()
        fields[column] = value
        altered[index] = " ".join(fields)
        return altered

    rejected = 0
    with (patch.object(wave, "expected_control", small), patch.object(wave, "expected_gate", full),
          redirect_stdout(None)):
        for run in (0, 1):
            rows = ["DEVICE Tesla T4 7.5"]
            for name, threads, shared in KERNELS:
                rows.append(f"KERNEL {name} {threads} 64 0 {shared} 2")
            rows.append("SETUP 0.300000000")
            for bits, probes in zip(wave.CONTROL_BITS, wave.CONTROL_PROBES, strict=True):
                for arm, family in enumerate((0, 1, 1)):
                    rows.append(row(bits, 1 << (bits-23), wave.SMALL, arm,
                                    small(bits, family), probes[family], 1))
            for arm, family in enumerate((0, 1, 1)):
                outcome = 500000, 150000, 0, 100+family, 0, 0
                rows.append(row(81, wave.WARM, wave.WIDTH, arm, outcome, 4, 110))
            scored = len(rows)
            for i, (bits, start, first) in enumerate(wave.windows(8+run)):
                rows.append(f"SENSOR {i} 0 870 74")
                u, v = (1, 2) if i % 4 < 2 else (2, 1)
                order = (0, u, v, v, u, 0) if first == 0 else (u, v, 0, 0, v, u)
                for triple in (order[:3], order[3:]):
                    for arm in triple:
                        family = int(arm != 0)
                        mask, passed, digest = full(start, family)
                        outcome = mask, passed, 0, digest, 0, 0
                        grouped_ms = (62 if triple.index(2) < triple.index(1) else 64) + 4*(bits == 71)
                        rows.append(row(bits, start, wave.WIDTH, arm, outcome, 11+family,
                                        (60, 80, grouped_ms)[arm]))
                rows.append(f"SENSOR {i} 1 945 76")
            rows.extend(["WALL 8.000000000", "PASS FOUR TRIO"])

            def check(records, **kwargs):
                report = dict(trial="\n".join(records), trial_seconds=9, trial_exit=0, trial_stderr="")
                return verify(report | kwargs, run)

            score = check(rows)
            assert score["two_blocks"] and score["wins"] == (0, 32)
            assert not score["cold"] and len(score["sensors"]) == 32
            assert check(changed(rows, -3, 4, "73"))["cold"]
            assert score["totals"] == (D("1.920"), D("2.560"), D("2.024"))
            assert score["ratio"] == D(2024)/1920 and score["gain"] == 1-D(2024)/2560
            assert score["ratios"]["159-first"] == D(1028)/1280
            assert score["ratios"]["grouped-first"] == D(996)/1280
            assert score["conservative"] == score["worst_width"] == D(134)/120
            assert not check(changed(rows, 5, 6, "1"))["two_blocks"]
            assert check(changed(rows, 6, 1, "0.600000000"))["conservative"] == D(".6")/wave.REFERENCE_SETUP
            pair = [i for i in range(scored+1, scored+7) if rows[i].split()[4] == "2"]
            slow = check(changed(rows, pair[0], 12, "0.120000000"))
            assert slow["conservative"] == 120/wave.REFERENCE_MS

            bad = [rows[:-1], rows+["extra"], rows[1:], rows[:7]+rows[8:],
                   changed(rows, 5, 5, "32389"), changed(rows, 5, 6, "3"),
                   changed(rows, 6, 1, "0.1"), changed(rows, -2, 1, "9.100000000"),
                   changed(rows, -2, 1, "6.500000000"), changed(rows, 9, 7, "473"),
                   changed(rows, scored-1, 7, "5"), changed(rows, scored-2, 9, "0000000000000000"),
                   changed(rows, scored, 1, "1"), changed(rows, scored+7, 2, "0"),
                   changed(rows, scored, 3, "0"), changed(rows, scored+7, 3, "3001"),
                   changed(rows, -3, 4, "0"), changed(rows, -3, 4, "121"),
                   rows[:scored]+rows[scored+1:], rows[:-3]+rows[-2:],
                   changed(rows, pair[0], 12, "0.000000000")]
            for column in range(1, 12):
                value = "ffffffffffffffff" if column >= 9 else str(int(rows[pair[0]].split()[column])+1)
                bad.append(changed(rows, pair[0], column, value))
            for column, value in ((7, "13"), (9, "1111111111111111")):
                altered = changed(rows, pair[0], column, value)
                bad.append(changed(altered, pair[1], column, value))
            for records, kwargs in ([(r, {}) for r in bad] +
                                    [(rows, {"trial_stderr": "error"}), (rows, {"trial_exit": 1}),
                                     (rows, {"trial_seconds": "NaN"})]):
                try:
                    check(records, **kwargs)
                except ValueError:
                    rejected += 1
                    continue
                raise AssertionError("Accepted damaged trio receipt")
    print("Simulated trio schedules checked 2, damaged receipts rejected", rejected)


if __name__ == "__main__":
    self_test()
