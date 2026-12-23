"""Audit the matched 142/141-round T4 pilot and score its preregistered contrasts."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
import json
import re

import gfn_discovery_shift_receipt as shift
import gfn_ring_chain_replay as chain
import gfn_t4


ARMS = "CRDX"
# Independent transcription of the four balanced rows in scored order.
ORDERS = (
    "CRDX XDRC CDXR RXDC CXRD DRXC".split(),
    "RCXD DXCR XCDR RDCX XRCD DCRX".split(),
    "CRXD DXRC CDRX XRDC CXDR RDXC".split(),
    "RCDX XDCR RXCD DCXR XCRD DRCX".split(),
)


def native_properties(build):
    props = re.findall(
        r"Function properties for (\w+)\n\s*(\d+) bytes stack frame, "
        r"(\d+) bytes spill stores, (\d+) bytes spill loads\n[^\n]*Used (\d+) registers\b([^\n]*)",
        build)
    assert build.count("Function properties for ") == len(props) == len({p[0] for p in props}) == 10
    assert all(frame == stores == loads == "0" for _, frame, stores, loads, _, _ in props)
    return props


def native(build):
    props = native_properties(build)
    for short, arm in enumerate("RX"):
        for multiplier in (1, 3):
            symbol = f"_ZN4ring8pipelineILi{multiplier}ELb{short}EEE"
            kernel, = [p for p in props if p[0].startswith(symbol)]
            registers = int(kernel[4])
            assert 0 < registers <= 64
            assert "smem" not in kernel[5] or re.findall(r"(\d+) bytes smem\b", kernel[5]) == ["0"]
            print("Pipeline", arm, multiplier, "registers", registers, "stack and spills zero")


def measurements(report, head, *, oracle_count=2, success="PASS SHIFT PAIR"):
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5 40 1"
    for _ in range(oracle_count):
        assert next(lines) == "ORACLE 23068672"
    assert next(lines) == f"CHAIN START {int(head[:29], 2):08X} 28 23068672 5"
    bits = head[29:]
    assert len(bits) == 1188 and bits.count("1") == 590
    rows, sensors = [], []
    for cycle in range(6):
        for phase in ("MP" if cycle%2 == 0 else "PM"):
            sample = next(lines).split()
            assert sample[:3] == ["SENSOR", str(cycle), str("MP".index(phase))]
            clock, temp = map(int, sample[3:])
            assert 1 <= clock <= 3000 and 0 <= temp <= 120
            sensors.append((clock, temp))
            steps = 33 if phase == "M" else 32
            for part, order in enumerate(ORDERS[(cycle+2)%4]):
                offset = (6*cycle+part)*steps
                triples = bits[offset:offset+steps].count("1") if phase == "M" else 0
                line = next(lines).split()
                expected = f"CHAIN {cycle} {phase} {part} {order} {offset} {steps} {triples}"
                assert line[:8] == expected.split(), expected
                times = dict(zip(ARMS, map(chain.positive, line[8:]), strict=True))
                times["F"] = min(times["C"], times["D"])
                rows.append(chain.Slice(cycle, phase, order, steps, times))
    assert list(lines) == ["CHAIN END 72 1188 1152 216", success]
    elapsed = sum(chain.total(rows, arm) for arm in ARMS)
    assert elapsed <= 1000*chain.positive(str(report["trial_seconds"]))
    for start in (0, 2, 4):
        clocks, temps = zip(*sensors[2*start:2*start+4], strict=True)
        print("Rounds", start, start+1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    return [row for row in rows if row.cycle >= 2]


def project(rows, arm, other):
    """Map one challenger and both controls into the three-arm decision rule."""
    projected = []
    for row in rows:
        order = row.order.replace(other, "").replace(arm, "R")
        times = {key: row.times[key] for key in "CDF"}
        times["R"] = row.times[arm]
        projected.append(chain.Slice(row.cycle, row.phase, order, row.steps, times))
    return projected


def ordinary(rows, arm, other):
    """Apply the original three-arm gate and price model to this schedule."""
    print("Scoring", arm, "as R against separate C and D")
    projected = project(rows, arm, other)
    passed = chain.evaluate(projected)
    shift.sensitivity(projected)
    return passed


def incremental(rows):
    """Descriptive checks on eight correlated phase-rounds from one device."""
    pooled = chain.saving(rows, "X", "R")
    c, d = chain.total(rows, "C"), chain.total(rows, "D")
    sham = 200*abs(c-d)/(c+d)
    chain.show("X vs R saving %, absolute C/D mean-relative gap %", [pooled, sham])
    effects = []
    for phase, group in chain.by_phase(rows):
        parts = [group, *chain.halves(group)]
        for earlier in (True, False):
            part = [row for row in group if (row.order.index("X") < row.order.index("R")) == earlier]
            assert len(part) == 12
            parts.append(part)
        gains = [chain.saving(part, "X", "R") for part in parts]
        chain.show(phase+" X vs R overall, halves, before, after %", gains)
        effects.extend(gains)
        rounds, omitted = [], []
        for cycle in range(2, 6):
            block = [row for row in group if row.cycle == cycle]
            assert len(block) == 6
            rounds.append(chain.saving(block, "X", "R"))
            rest = [row for row in rows if row.phase != phase or row.cycle != cycle]
            assert len(rest) == 42
            omitted.append(chain.saving(rest, "X", "R"))
        chain.show(phase+" X vs R rounds 2–5 %", rounds)
        chain.show("Pooled after omitting "+phase+" round 2–5 %", omitted)
        effects.extend(rounds)
        effects.extend(omitted)
    return pooled > sham and min(effects) > 0


def checked_trial(Trial, attempt, manifest):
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
    head = shift.schedule(Trial, folder, report["source"], manifest)
    return report, head


def replay(attempt, manifest):
    from gfn_discovery_shift_pair import Trial

    report, head = checked_trial(Trial, attempt, manifest)
    native(report["build_stderr"])
    with localcontext() as context:
        context.prec = 60
        rows = measurements(report, head)
        original = ordinary(rows, "R", "X")
        shorter = ordinary(rows, "X", "R")
        gain = incremental(rows)
    signal = original and shorter and gain
    print("Ordinary gates R, X, incremental, signal for replication only", original, shorter, gain, signal)
    return signal


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    parser.add_argument("--manifest", required=True, help="SHA256 of the sorted JSON source hash map")
    args = parser.parse_args()
    replay(args.attempt, args.manifest)
