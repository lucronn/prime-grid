"""Replay the row-local carry pilot and apply the declared timing decisions."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal
import json
import re

from gfn_ring_chain_replay import (
    ARMS, ORDERS, RACE, Slice, exponent_head, positive, saving, show, total,
)
from gfn_ring_rows_t4 import ROUNDS, WARMUP, Trial, gfn_t4
from gfn_warp_replay import source_manifest


MANIFEST = "e9e69e5e293eeb7ccdfa45d9b07dd1461511fa6613077a3f6537382196b40681"
TARGET = Decimal("0.841")


def schedule(recorded, trial=Trial, expected=MANIFEST):
    hashes, pin = source_manifest(trial)
    assert recorded == hashes and pin == expected
    head = f"{exponent_head('four'):03197b}"
    words = re.findall(r"0x([0-9A-F]{12})ULL", trial.payload()["ring_schedule.h"])
    assert int(head[:29], 2) == 0x1384FA3E and len(words) == 66
    bits = "".join(f"{int(word, 16):048b}" for word in words)
    assert bits == head[29:] and bits.count("1") == 1585
    assert bits[WARMUP*198:].count("1") == 600
    return bits


def resources(lines, build, check_transforms=None):
    assert next(lines) == "DEVICE Tesla T4 7.5 40 1"
    native = re.findall(
        r"Function properties for (\w+)\n\s*(\d+) bytes stack frame, "
        r"(\d+) bytes spill stores, (\d+) bytes spill loads\n[^\n]*Used (\d+) registers,([^\n]*)",
        build)
    expected = 15 if check_transforms else 12
    assert len(native) == len({row[0] for row in native}) == expected
    assert all(frame == stores == loads == "0" for _, frame, stores, loads, _, _ in native)
    registers = []
    for name in ("4ring", "3row"):
        for mult in (1, 3):
            symbol = f"_ZN{name}8pipelineILi{mult}EEE"
            kernel, = [p for p in native if p[0].startswith(symbol)]
            regs = int(kernel[4])
            assert 0 < regs <= 64 and "32768 bytes smem" in kernel[5]
            assert next(lines) == f"RESOURCE {mult} 75 {regs} 32768 0 512 2 1"
            registers.append(regs)
    if check_transforms:
        check_transforms(lines, native)
    sync = next(lines).split()
    assert sync[:4] == ["SYNC", "2", "8", "129"]
    elapsed, micros = map(positive, sync[4:])
    assert abs(elapsed*1000/(8*129)-micros) < Decimal("0.000000002")
    for mult in (1, 3, 1, 3):
        assert next(lines) == f"CHECK {mult} 23068672 9 4"
    print(expected, "kernels clean, control then challenger registers", registers, "empty grid µs", micros)


def tour(lines, bits):
    assert next(lines) == "CHAIN START 1384FA3E 28 23068672 4"
    rows, sensors = [], []
    for cycle in range(ROUNDS):
        for phase in ("MP" if cycle%2 == 0 else "PM"):
            sensor = next(lines).split()
            assert sensor[:3] == ["SENSOR", str(cycle), str("MP".index(phase))]
            clock, temp = map(int, sensor[3:])
            assert 1 <= clock <= 3000 and 0 <= temp <= 120
            sensors.append((clock, temp))
            count = 33 if phase == "M" else 32
            for part in range(6):
                order = ORDERS[(part+cycle)%6]
                offset = (6*cycle+part)*count
                triples = bits[offset:offset+count].count("1") if phase == "M" else 0
                line = next(lines).split()
                assert line[:8] == f"CHAIN {cycle} {phase} {part} {order} {offset} {count} {triples}".split()
                times = dict(zip(ARMS, map(positive, line[8:]), strict=True))
                times["F"] = min(times["C"], times["D"])
                times["A"] = (times["C"]+times["D"])/2
                rows.append(Slice(cycle, phase, order, count, times))
    assert next(lines) == "CHAIN END 192 3168 3072 384" and len(rows) == 192
    for start, stop in ((0, WARMUP), (WARMUP, WARMUP+3), (WARMUP+3, ROUNDS)):
        clocks, temps = zip(*sensors[2*start:2*stop], strict=True)
        print("Rounds", start, stop-1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    return rows


def measurements(report, bits, check_transforms=None):
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    resources(lines, report["build_stderr"], check_transforms)
    elapsed = 0
    if check_transforms:
        warm = tour(lines, bits)
        assert next(lines) == "PREHEAT COMPLETE"
        elapsed = sum(total(warm, arm) for arm in ARMS)
    rows = tour(lines, bits)
    elapsed += sum(total(rows, arm) for arm in ARMS)
    assert elapsed <= 1000*positive(str(report["trial_seconds"]))
    return lines, [row for row in rows if row.cycle >= WARMUP]


def groups(rows):
    for phase in "MP":
        group = [row for row in rows if row.phase == phase]
        halves = group[:18], group[18:]
        assert len(group) == 36 and all(len({s.cycle for s in half}) == 3 for half in halves)
        yield phase, group, halves


def stable(rows):
    largest = 0
    for phase, _, halves in groups(rows):
        first, last = halves
        drift = [100*(total(last, arm)/total(first, arm)-1) for arm in ARMS]
        gaps = []
        for part in halves:
            c, d = total(part, "C"), total(part, "D")
            gaps.append(100*abs(c-d)/min(c, d))
        show(phase+" drift CRD, duplicate gaps %", drift+gaps)
        largest = max(largest, *map(abs, drift+gaps))
    return largest <= 2


def direct(rows, arm, ref):
    gains = []
    for _, group, halves in groups(rows):
        gains.extend(saving(part, arm, ref) for part in (group, *halves))
        for earlier in (True, False):
            part = [r for r in group if (r.order.index(arm) < r.order.index(ref)) == earlier]
            assert len(part) == 18
            gains.append(saving(part, arm, ref))
    overall = saving(rows, arm, ref)
    show(arm+" vs "+ref+" overall, each M/P overall, halves, earlier/later %", [overall, *gains])
    return overall >= TARGET and min(gains) > 0


def evaluate(rows):
    assert len(rows) == 72 and sum(s.steps for s in rows) == 2340
    clean = stable(rows)
    nulls = [direct(rows, a, b) for a, b in (("C", "D"), ("D", "C"))]
    wins = [direct(rows, "R", ref) for ref in "CD"]
    bracket = [r for r in rows if r.order[1] == "R"]
    assert len(bracket) == 24
    passed = True
    for label, group in [("all", rows), ("bracket", bracket), *[(p, g) for p, g, _ in groups(rows)]]:
        steps = sum(row.steps for row in group)
        calls = steps-len(group)
        gain = saving(group, "R", "F")
        passed &= gain >= TARGET
        count = sum(r.times["R"] < r.times["F"] for r in group)
        print(label, "R wins vs F", count, "of", len(group), "internal calls", calls)
        show("ms/step CRDFA", [total(group, arm)/steps for arm in "CRDFA"])
        show("µs saved per step vs F and A",
             [1000*(total(group, ref)-total(group, "R"))/steps for ref in "FA"])
        show("saving vs F and A %, µs saved and needed per internal call",
             [gain, saving(group, "R", "A"), 1000*(total(group, "F")-total(group, "R"))/calls,
              10*TARGET*total(group, "F")/calls])
    for phase, group, halves in groups(rows):
        edges = [[r for r in group if r.order[i]=="R"] for i in (0, 2)]
        assert all(len(edge) == 12 for edge in edges)
        gains = [saving(part, "R", "F") for part in (*halves, *edges)]
        show(phase+" vs F halves, first and last slot %", gains)
        passed &= min(gains) > 0
    passed &= clean and not any(nulls) and all(wins)
    print("Stable", clean, "false wins", *nulls, "pilot pass", passed)
    return passed


def verified_rows(attempt, trial=Trial, pin=MANIFEST, check_transforms=None):
    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] and ledger["metered"] == 0
    print(folder.name, "report", receipt["report_sha256"])
    print("Build, trial, received, released s", report["build_seconds"], report["trial_seconds"],
          receipt["received"]-receipt["started"], receipt["released"]-receipt["started"])
    print("Checks, peak rate, elapsed equivalent, metered CU", len(receipt["meter_checks"]),
          receipt["peak_rate"], ledger["elapsed_estimate"], ledger["metered"])
    bits = schedule(report["source"], trial, pin)
    lines, rows = measurements(report, bits, check_transforms)
    assert list(lines) == [trial.success]
    return rows


def replay(attempt, trial=Trial, pin=MANIFEST, check_transforms=None):
    return evaluate(verified_rows(attempt, trial, pin, check_transforms))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    replay(parser.parse_args().attempt)
