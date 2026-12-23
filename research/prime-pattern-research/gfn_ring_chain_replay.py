"""Verify the cooperative GFN chain receipt and apply the preregistered comparisons."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal
from hashlib import sha256
from itertools import permutations
import json
import re

from gfn_dither_replay import positive
from gfn_grid_timing import exponent_head
from gfn_ring_chain_t4 import Trial, gfn_t4
from mersenne_guarded_replay import RACE


MANIFEST = "b709d30e0db2662bea3f775650a8ee9b83646035d2f0e9640e869bc5be8b653c"
ARMS = "CRD"
ORDERS = tuple("".join(p) for p in permutations(ARMS))


def schedule(recorded):
    payload = Trial.payload()
    hashes = {name: sha256(body.encode()).hexdigest() for name, body in payload.items()}
    assert recorded == hashes and sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest() == MANIFEST
    head = f"{exponent_head('four'):03197b}"
    words = re.findall(r"0x([0-9A-F]{12})ULL", payload["ring_schedule.h"])
    assert int(head[:29], 2) == 0x1384FA3E
    assert "".join(f"{int(word, 16):048b}" for word in words) == head[29:]
    return head[29:]


def native(lines, build):
    assert next(lines) == "DEVICE Tesla T4 7.5 40 1"
    props = re.findall(
        r"Function properties for (\w+)\n\s*(\d+) bytes stack frame, "
        r"(\d+) bytes spill stores, (\d+) bytes spill loads\n[^\n]*Used (\d+) registers,([^\n]*)",
        build)
    assert len(props) == len({p[0] for p in props}) == 10
    assert all(frame == stores == loads == "0" for _, frame, stores, loads, _, _ in props)
    for multiplier in (1, 3):
        symbol = f"_ZN4ring8pipelineILi{multiplier}EEE"
        kernel, = [p for p in props if p[0].startswith(symbol)]
        regs = int(kernel[4])
        assert 0 < regs <= 64 and "32768 bytes smem" in kernel[5]
        assert next(lines) == f"RESOURCE {multiplier} 75 {regs} 32768 0 512 2 1"
    sync = next(lines).split()
    assert sync[:4] == ["SYNC", "2", "8", "129"]
    total, micros = map(positive, sync[4:])
    assert abs(total*1000/(8*129)-micros) < Decimal("0.000000002")
    for multiplier in (1, 3):
        assert next(lines) == f"CHECK {multiplier} 23068672 9 4"
    print("Ten native kernels clean, empty grid microseconds", micros)


@dataclass(frozen=True)
class Slice:
    cycle: int
    phase: str
    order: str
    steps: int
    times: dict[str, Decimal]


def measurements(report, bits):
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    native(lines, report["build_stderr"])
    assert next(lines) == "CHAIN START 1384FA3E 28 23068672 4"
    rows, sensors = [], []
    for cycle in range(6):
        for phase in ("MP" if cycle%2 == 0 else "PM"):
            sample = next(lines).split()
            assert sample[:3] == ["SENSOR", str(cycle), str("MP".index(phase))]
            clock, temp = map(int, sample[3:])
            assert 1 <= clock <= 3000 and 0 <= temp <= 120
            sensors.append((clock, temp))
            steps = 33 if phase == "M" else 32
            for part in range(6):
                order = ORDERS[(part+cycle)%6]
                offset = (6*cycle+part)*steps
                triples = bits[offset:offset+steps].count("1") if phase == "M" else 0
                line = next(lines).split()
                assert line[:8] == f"CHAIN {cycle} {phase} {part} {order} {offset} {steps} {triples}".split()
                times = dict(zip(ARMS, map(positive, line[8:]), strict=True))
                times["F"] = min(times["C"], times["D"])
                rows.append(Slice(cycle, phase, order, steps, times))
    assert list(lines) == ["CHAIN END 72 1188 1152 144", Trial.success]
    assert bits[:1188].count("1") == 595
    assert sum(total(rows, arm) for arm in ARMS) <= 1000*positive(str(report["trial_seconds"]))
    for label, start in (("warmup", 0), ("first", 4), ("last", 8)):
        clocks, temps = zip(*sensors[start:start+4], strict=True)
        print(label, "MHz", min(clocks), max(clocks), "degrees C", min(temps), max(temps))
    return [row for row in rows if row.cycle >= 2]


def total(rows, arm):
    return sum(row.times[arm] for row in rows)


def saving(rows, arm, ref):
    return 100*(1-total(rows, arm)/total(rows, ref))


def halves(rows):
    return [row for row in rows if row.cycle < 4], [row for row in rows if row.cycle >= 4]


def by_phase(rows):
    for phase in "MP":
        group = [row for row in rows if row.phase == phase]
        assert len(group) == 24
        yield phase, group


def show(label, values):
    print(label, *(round(value, 6) for value in values))


def stable(rows):
    worst = 0
    for phase, group in by_phase(rows):
        first, last = halves(group)
        assert len(first) == len(last) == 12
        drift = [100*(total(last, arm)/total(first, arm)-1) for arm in ARMS]
        gaps = []
        for part in (first, last):
            c, d = total(part, "C"), total(part, "D")
            gaps.append(100*abs(c-d)/min(c, d))
        show(f"{phase} drift CRD and duplicate gaps %", drift+gaps)
        worst = max(worst, *map(abs, drift+gaps))
    return worst <= 2


def compare(rows, arm, ref):
    pooled = saving(rows, arm, ref)
    wins = sum(row.times[arm] < row.times[ref] for row in rows)
    print(arm, "vs", ref, "wins", wins, "of", len(rows), "saved %", round(pooled, 6))
    passed = pooled >= 1
    for phase, group in by_phase(rows):
        groups = [group, *halves(group)]
        if ref != "F":
            for earlier in (True, False):
                part = [row for row in group if (row.order.index(arm) < row.order.index(ref)) == earlier]
                assert len(part) == 12
                groups.append(part)
        gains = [saving(part, arm, ref) for part in groups]
        show(phase+" overall, halves"+(", before, after" if ref != "F" else "")+" %", gains)
        passed &= min(gains) > 0
    return passed


def evaluate(rows):
    steps = sum(row.steps for row in rows)
    assert len(rows) == 48 and steps == 1560
    show("ms/step C R D F", [total(rows, arm)/steps for arm in "CRDF"])
    for phase, group in by_phase(rows):
        show(phase+" ms/step C R D F", [total(group, arm)/sum(s.steps for s in group) for arm in "CRDF"])
    clean = stable(rows)
    nulls = [compare(rows, "C", "D"), compare(rows, "D", "C")]
    wins = [compare(rows, "R", ref) for ref in "FCD"]
    passed = clean and not any(nulls) and all(wins)
    print("Stable", clean, "nulls", *nulls, "advance", passed)
    return passed


def sensitivity(rows):
    """Stress comparisons on one receipt, separate from the preregistered decision."""
    rates = {"M": ("6.450033048", "6.938787741"), "P": ("6.313053088", "6.931077891")}
    print("Retrospective only, speed ratio", round(total(rows, "F")/total(rows, "R"), 8))
    print("Time saved in 1560 steps, ms", total(rows, "F")-total(rows, "R"))
    for phase, group in by_phase(rows):
        slow = max(row.times["R"] for row in group)
        fast = min(row.times["F"] for row in group)
        rounds = [[row for row in group if row.cycle == i] for i in range(2, 6)]
        slow_round = max(total(part, "R") for part in rounds)
        fast_round = min(total(part, "F") for part in rounds)
        show(phase+" slow R, fast ordinary ms, adverse slice and round savings %",
             [slow, fast, 100*(1-slow/fast), 100*(1-slow_round/fast_round)])
        earlier, conditional = map(Decimal, rates[phase])
        print(phase, "required saving %", round(100*(1-earlier/conditional), 6))
    bracket = [row for row in rows if row.order[1] == "R"]
    assert len(bracket) == 16
    for phase in ("M", "P", "all"):
        group = [row for row in bracket if phase == "all" or row.phase == phase]
        control = total(group, "F")
        deficit = control-total(group, "R")/Decimal(".99")
        gap = sum(abs(row.times["C"]-row.times["D"]) for row in group)
        show(phase+" bracketed saving %, deficit ms, deficit %",
             [saving(group, "R", "F"), deficit, 100*deficit/control])
        print(phase, "deficit / gaps", round(deficit/gap, 6) if gap else "undefined")


def replay(attempt):
    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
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
    bits = schedule(report["source"])
    rows = measurements(report, bits)
    passed = evaluate(rows)
    sensitivity(rows)
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    replay(parser.parse_args().attempt)
