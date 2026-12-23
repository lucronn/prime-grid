"""Verify a short four-tile T4 chain receipt against its preregistered manifest."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal
from hashlib import sha256
import json
import re

import gfn_ring_chain_replay as chain
from gfn_ring_stream_t4 import Trial
import gfn_t4


PHASE_TARGET = Decimal("0.841")
STREAM_KERNEL = re.compile(
    r"Function properties for _ZN6(hinted|normal)8pipelineILi([13])EEE\w*\n"
    r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
    r"[^\n]*Used (\d+) registers,([^\n]*)")


def schedule(recorded, manifest):
    payload = Trial.payload()
    assert recorded == {name: sha256(body.encode()).hexdigest() for name, body in payload.items()}
    assert sha256(json.dumps(recorded, sort_keys=True).encode()).hexdigest() == manifest
    head = f"{chain.exponent_head('four'):03197b}"
    words = re.findall(r"0x([0-9A-F]{12})ULL", payload["ring_schedule.h"])
    assert int(head[:29], 2) == 0x1384FA3E
    assert "".join(f"{int(word, 16):048b}" for word in words) == head[29:]
    return head[29:]


def measurements(report, bits):
    """Verify the four additional kernels, then replay the common ten and all timings."""
    build = report["build_stderr"]
    assert build.count("Function properties for ") == 14
    lines = report["trial"].splitlines()
    assert lines[-1] == Trial.success
    extra = STREAM_KERNEL.findall(build)
    assert len(extra) == 4
    expected = []
    for arm, namespace in (("R", "hinted"), ("D", "normal")):
        for multiplier in ("1", "3"):
            kernel, = [entry for entry in extra if entry[:2] == (namespace, multiplier)]
            regs, usage = kernel[2:]
            assert 0 < int(regs) <= 64
            assert "smem" not in usage or re.findall(r"(\d+) bytes smem\b", usage) == ["0"]
            expected.append(f"STREAM {arm} {multiplier} 75 {regs} 65536 0 1024 1")
    assert lines[6:10] == expected
    for line in expected:
        print(line)
    common = dict(report, build_stderr=STREAM_KERNEL.sub("", build),
                  trial="\n".join(lines[:6]+lines[10:-1]+[chain.Trial.success]))
    return chain.measurements(common, bits)


def position_check(rows):
    """Retrospective comparison at equal launch positions within each round and phase."""
    pairs = (("R", "C"), ("D", "C"), ("R", "D"))
    wins = {pair: 0 for pair in pairs}
    for _, group in chain.by_phase(rows):
        for cycle in range(2, 6):
            block = [row for row in group if row.cycle == cycle]
            assert sorted(row.order for row in block) == sorted(chain.ORDERS)
            for position in range(3):
                times = {}
                for arm in chain.ARMS:
                    matched = [row for row in block if row.order[position] == arm]
                    assert len(matched) == 2
                    times[arm] = chain.total(matched, arm)
                for trial, control in pairs:
                    wins[trial, control] += int(times[trial] < times[control])
    print("Retrospective position wins out of 24", wins)


def evaluate(rows):
    steps = sum(row.steps for row in rows)
    assert len(rows) == 48 and steps == 1560
    chain.show("ms/step CRD", [chain.total(rows, arm)/steps for arm in chain.ARMS])
    worst = 0
    for phase, group in chain.by_phase(rows):
        count = sum(row.steps for row in group)
        chain.show(phase+" ms/step CRD", [chain.total(group, arm)/count for arm in chain.ARMS])
        first, last = chain.halves(group)
        assert len(first) == len(last) == 12
        drift = [100*(chain.total(last, arm)/chain.total(first, arm)-1) for arm in chain.ARMS]
        chain.show(phase+" half drift % CRD", drift)
        worst = max(worst, *map(abs, drift))
    print("Maximum absolute half drift %", round(worst, 6))
    passed = []
    for arm in "RD":
        wins = chain.compare(rows, arm, "C")
        gains = [chain.saving(group, arm, "C") for _, group in chain.by_phase(rows)]
        if wins and min(gains) > PHASE_TARGET:
            passed.append(arm)
    print("Hint diagnostic")
    chain.compare(rows, "R", "D")
    position_check(rows)
    if worst > 2:
        print("Inconclusive for advancement, absolute half drift exceeds 2%")
        return []
    print("Advance", " ".join(passed) or "neither")
    return passed


def replay(attempt, manifest):
    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(chain.RACE/("cuda-"+Trial.name), attempt)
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
    bits = schedule(report["source"], manifest)
    return evaluate(measurements(report, bits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    parser.add_argument("manifest", help="expected SHA256 of the sorted JSON source hash map")
    args = parser.parse_args()
    replay(args.attempt, args.manifest)
