"""Check the split-column T4 receipt and score the last four of sixteen rounds."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal
import json
import re

import gfn_ring_chain_replay as chain
import gfn_ring_rows_replay as rows
from gfn_ring_split_t4 import ROUNDS, WARMUP, Trial
from gfn_ring_stream_replay import position_check
import gfn_t4


def resources(lines, build):
    assert next(lines) == "DEVICE Tesla T4 7.5 40 1"
    native = re.findall(
        r"Function properties for (\w+)\n\s*(\d+) bytes stack frame, "
        r"(\d+) bytes spill stores, (\d+) bytes spill loads\n[^\n]*Used (\d+) registers,([^\n]*)",
        build)
    assert build.count("Function properties for ") == len(native) == len({k[0] for k in native}) == 12
    assert all(frame == stores == loads == "0" for _, frame, stores, loads, _, _ in native)
    registers = []
    # The split probe opts in to 64 KiB of dynamic shared memory. Only the
    # static allocation appears in ptxas and cudaFuncAttributes.sharedSizeBytes.
    for namespace, static, threads, active in (("4ring", 32768, 512, 2), ("5split", 0, 1024, 1)):
        for mult in (1, 3):
            symbol = f"_ZN{namespace}8pipelineILi{mult}EEE"
            kernel, = [k for k in native if k[0].startswith(symbol)]
            regs = int(kernel[4])
            assert 0 < regs <= 64
            if "smem" in kernel[5]:
                assert re.findall(r"(\d+) bytes smem\b", kernel[5]) == [str(static)]
            else:
                assert static == 0
            assert next(lines) == f"RESOURCE {mult} 75 {regs} {static} 0 {threads} {active} 1"
            registers.append(regs)
    sync = next(lines).split()
    assert sync[:4] == ["SYNC", "2", "8", "129"]
    elapsed, micros = map(chain.positive, sync[4:])
    assert abs(elapsed*1000/(8*129)-micros) < Decimal("0.000000002")
    for mult in (1, 3, 1, 3):
        assert next(lines) == f"CHECK {mult} 23068672 9 4"
    print("12 kernels clean, control then split registers", registers, "empty grid µs", micros)


def measurements(report, bits):
    assert (ROUNDS, WARMUP) == (16, 12)
    scored_bits = bits[WARMUP*198:]
    assert scored_bits.count("1") == 408 and scored_bits[32::33].count("1") == 14
    assert not report["trial_stderr"]
    output = report["trial"].splitlines()
    lines = iter(output)
    resources(lines, report["build_stderr"])
    # The shared parser prints ranges for the older ten-round warmup.
    with redirect_stdout(None):
        records = rows.tour(lines, bits)
    sensors = [tuple(map(int, row.split()[3:])) for row in output if row.startswith("SENSOR ")]
    assert len(sensors) == 2*ROUNDS
    for start, stop in ((0, WARMUP), (WARMUP, 14), (14, ROUNDS)):
        clocks, temps = zip(*sensors[2*start:2*stop], strict=True)
        print("Rounds", start, stop-1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    assert list(lines) == [Trial.success]
    elapsed = sum(chain.total(records, arm) for arm in chain.ARMS)
    assert elapsed <= 1000*chain.positive(str(report["trial_seconds"]))
    # Map the two scored halves to rounds 2–3 and 4–5 for the chain comparisons.
    return [replace(r, cycle=r.cycle-WARMUP+2) for r in records if r.cycle >= WARMUP]


def score(scored):
    passed = chain.evaluate(scored)
    gains = [chain.saving(group, "R", "F") for _, group in chain.by_phase(scored)]
    chain.show("Split vs faster control, mixed and plain saved %", gains)
    passed &= min(gains) >= Decimal("0.5")
    position_check(scored)
    positions = []
    for position in range(3):
        group = [row for row in scored if row.order[position] == "R"]
        assert len(group) == 16
        positions.append(chain.saving(group, "R", "F"))
    chain.show("R vs F saved % when R runs first, second, last", positions)
    bracket = [row for row in scored if row.order[1] == "R"]
    for label, group in (("All", scored), ("Between controls", bracket)):
        boundaries = sum(row.steps-1 for row in group)
        saved = chain.total(group, "F")-chain.total(group, "R")
        slower = sum(max(r.times["C"], r.times["D"]) for r in group)
        gains_by_control = [chain.saving(group, "R", ref) for ref in ("F", "A")]
        gains_by_control.append(100*(1-chain.total(group, "R")/slower))
        chain.show(label+" saved % vs faster, mean, slower control", gains_by_control)
        print(label, "µs saved per internal call vs faster control", round(1000*saved/boundaries, 6))
    print("Advance split", passed)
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
    bits = rows.schedule(report["source"], Trial, manifest)
    return score(measurements(report, bits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    parser.add_argument("manifest", help="expected SHA256 of the sorted JSON source hash map")
    args = parser.parse_args()
    replay(args.attempt, args.manifest)
