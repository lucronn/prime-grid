"""Validate a sustained parity versus ring receipt and its matched campaign prices."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, InvalidOperation, localcontext
from hashlib import sha256
from io import StringIO
import json
import re

import gfn_discovery_match_rates as rates
from gfn_discovery_match_t4 import configuration
from gfn_discovery_parity_receipt import check_header
from gfn_grid_timing import exponent_head
from gfn_ring_chain_replay import RACE, Slice
from gfn_ring_materialization import ARCHIVE
import gfn_ring_sustained_replay as sustained
import gfn_t4
from gfn_warp_replay import receipt_parser
import gfn_warp_vector_replay as cross
from gfn_warp_vector_replay import O as R, P, V, Q


MANIFESTS = {
    "four": {"b993205f4b24a60e5a8ac58d308cca03801a1a593ea8ee56145d828c1b13c6ff"},
    "one": {"cfc6f312de89ae014d5b29536a9702d70c214143d0126472b7b8a21a7757edc4"},
}
ARMS = "RPVQ"
SUCCESS = "PASS DISCOVERY MATCH"
END = "PARITY END 40 480 23068672 2097152"

# Mangled entry, threads, static shared bytes and required resident blocks.
PARITY = (
    (r"11parity_ring8pipelineILi1EEEvPjPKN16parity_transform4BankEPKtPKhPh", 1024, 0, 1),
    (r"11parity_ring8pipelineILi3EEEvPjPKN16parity_transform4BankEPKtPKhPh", 1024, 0, 1),
    (r"16parity_transform6detail7columnsILb0EEEvPjPKjPKNS_4BankE", 512, 32768, 2),
    (r"16parity_transform6detail7columnsILb1EEEvPjPKjPKNS_4BankE", 512, 32768, 2),
    (r"16parity_transform6detail6middleEPjPKNS_4BankE", 256, 17408, 3),
    (r"11direct_exit5carryILi1EEEvPKjPKtPjPKhPh", 256, 7168, 2),
    (r"11direct_exit5carryILi3EEEvPKjPKtPjPKhPh", 256, 7168, 2),
    (r"\d+_GLOBAL__N__\w+_gfn_discovery_match_trial_cu_\w+7compareEPKjS1_S1_PKhS3_S3_Pj",
     256, 0, 1),
)


def native(build):
    """Check R separately. The original sustained parser checks the twelve control kernels."""
    headers = re.findall(r"Function properties for (\w+)", build)
    registers = []
    for symbol, threads, shared, required in PARITY:
        name, = [s for s in headers if re.fullmatch("_ZN"+symbol, s)]
        pattern = (rf"Function properties for {name}\n"
                   r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                   r"[^\n]*Used (\d+) registers\b([^\n]*)")
        (value, details), = re.findall(pattern, build)
        regs = int(value)
        static = re.findall(r"(\d+) bytes smem\b", details)
        if not 0 < regs <= 255 or (static or ["0"]) != [str(shared)]:
            raise ValueError("invalid parity resources for "+name)
        rounded = (regs+7)//8*8
        capacity = min(1024//threads, 65536//(threads*rounded))
        if shared:
            capacity = min(capacity, 65536//shared)
        if capacity < required:
            raise ValueError("insufficient parity occupancy for "+name)
        if threads == 1024:
            registers.append(regs)
    return registers


def measurements(point, report, bits, parity_bits):
    """Check R initialization and endpoints, then parse the original chronology in full."""
    for key, value in configuration(point).identity.items():
        if type(report.get(key)) is not type(value) or report[key] != value:
            raise ValueError("wrong matched trial identity")
    lines = report["trial"].splitlines()
    regs = native(report["build_stderr"])
    device = "DEVICE Tesla T4 7.5 40 1"
    expected = [
        device,
        f"PARITY KERNEL 1 {regs[0]} 65536 1",
        f"PARITY KERNEL 3 {regs[1]} 65536 1",
        "ORACLE 23068672 2097152 262144",
        "ORACLE 23068672 2097152 262144",
        "WITNESS 1212 1", "WARM 0 15E064A8 2",
        "WITNESS 1220 0", "WARM 1 15E064A8 2",
        "CHAIN START 15E064A8 28 23068672 2097152 7",
        f"PARITY BLOCK 0 396 {parity_bits[29:425].count('1')}",
        "PARITY BLOCK 1 384 0",
    ]
    stop = next(i for i, line in enumerate(lines) if line.startswith("SENSOR "))
    start = stop-len(expected)
    if lines[start:stop] != expected:
        raise ValueError("incorrect parity resources, oracle, warmup or block")
    if lines[-2:] != [END, SUCCESS]:
        raise ValueError("incomplete matched replay")
    original = sustained.configuration(point)
    # Only the calibration tag and success line change in the control log.
    # The matched trial identity is verified before translating these two fields.
    cleaned = lines[:start]+lines[stop:-2]+[original.success]
    legacy = dict(report, trial="\n".join(cleaned), calibration=original.name)
    run = sustained.read_run(point, legacy, bits)
    if not run.result.clean or run.active < 3 or run.column_blocks < 2:
        raise ValueError("control kernel resource failure")
    return run


def evaluate(run):
    samples = [s for s in run.result.slices if s.cycle >= 4]
    assert len(samples) == 144 and sum(s.count for s in samples) == 4680
    # Slot 0 represents R only during replay. Relabel diagnostics locally.
    log = StringIO()
    with redirect_stdout(log):
        stable = sustained.stable(run)
        nulls = [cross.relative(samples, a, b) for a, b in ((P, Q), (Q, P))]
        wins = [cross.relative(samples, R, control) for control in (P, Q, V)]
        faster = cross.fast_control(samples, R)
        baseline = cross.fast_control(samples, V)
    print(log.getvalue().replace("OPVQ", ARMS).replace("O vs", "R vs")
          .replace("octet vs", "R vs").replace("vector vs", "V vs"), end="")
    passed = stable and not any(nulls) and all(wins) and faster
    print("Stable", stable, "P/Q false wins", *nulls, "V vs paired diagnostic", baseline,
          "R timing gate", passed)
    # read_run maps physical cycles 14..19 to 4..9 and records ms per step.
    rows = []
    for sample in samples:
        cycle = sample.cycle+sustained.WARMUP-4
        order = "".join(ARMS[int(arm)] for arm in sample.order)
        times = {arm: sample.count*t for arm, t in zip(ARMS, sample.rates, strict=True)}
        rows.append(Slice(cycle, "MP"[sample.phase], order, sample.count, times))
    return rows, passed


def validated_run(point, attempt):
    """Validate the archived trial, including the source, device and replay checks."""
    if not __debug__:
        raise RuntimeError("enable all receipt checks")
    trial = configuration(point)
    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    if not receipt["zero_balance"] or ledger["metered"] != 0:
        raise ValueError("expected a zero-balance trial with zero metered usage")
    print(point, folder.name, "report", receipt["report_sha256"], "meter checks",
          len(receipt["meter_checks"]), "build and trial seconds",
          report["build_seconds"], report["trial_seconds"])
    # This parser regenerates source_manifest, checks the pin and verifies
    # both control headers against the independently enclosed exponent.
    parser = receipt_parser(configuration, MANIFESTS)
    sources = folder/"source"
    bits = parser.check_sources(point, sources, report["source"])
    parity_bits = check_header((sources/"parity_schedule.h").read_text())
    with localcontext() as context:
        context.prec = 60
        return measurements(point, report, bits, parity_bits)


def verify(point, attempt):
    run = validated_run(point, attempt)
    with localcontext() as context:
        context.prec = 60
        rows, timing = evaluate(run)
        price = rates.score(rows)
    if not (timing and price):
        raise SystemExit("Matched trial failed a timing or campaign gate")


def fixture(point):
    """Use the archived V chronology and diagnostics, replacing only replay slot zero."""
    attempt, digest = ARCHIVE[point]
    raw = (RACE/("cuda-gfn-ring-sustained-"+point)/attempt/"report.json").read_bytes()
    assert sha256(raw).hexdigest() == digest
    report = json.loads(raw)
    report["calibration"] = configuration(point).name
    lines = report["trial"].splitlines()
    for i, line in enumerate(lines):
        if line.startswith("CROSS "):
            fields = line.split()
            fields[4] = "4.0000000"
            lines[i] = " ".join(fields)
    lines[88:88] = [
        "DEVICE Tesla T4 7.5 40 1", "PARITY KERNEL 1 64 65536 1", "PARITY KERNEL 3 64 65536 1",
        "ORACLE 23068672 2097152 262144", "ORACLE 23068672 2097152 262144",
        "WITNESS 1212 1", "WARM 0 15E064A8 2", "WITNESS 1220 0", "WARM 1 15E064A8 2",
        "CHAIN START 15E064A8 28 23068672 2097152 7", "PARITY BLOCK 0 396 200",
        "PARITY BLOCK 1 384 0",
    ]
    lines[-1:] = [END, SUCCESS]
    report["trial"] = "\n".join(lines)
    for (symbol, _, shared, _), regs in zip(PARITY, (64, 64, 64, 64, 80, 43, 43, 14), strict=True):
        if "compare" in symbol:
            symbol = "61_GLOBAL__N__abcd_28_gfn_discovery_match_trial_cu_ef127compareEPKjS1_S1_PKhS3_S3_Pj"
        report["build_stderr"] += (
            f"Function properties for _ZN{symbol}\n"
            "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
            f"Used {regs} registers, {shared} bytes smem\n")
    return report


def self_test():
    from gfn_discovery_parity_schedule import schedule

    with redirect_stdout(None):
        parity_bits = check_header(schedule())
    for point in ARCHIVE:
        bits = f"{exponent_head(point):03197b}"
        report = fixture(point)
        trial = report["trial"]
        build = report["build_stderr"]

        def read(**changes):
            return measurements(point, dict(report, **changes), bits, parity_bits)

        def reject(**changes):
            try:
                read(**changes)
            except (AssertionError, InvalidOperation, StopIteration, ValueError):
                return
            raise RuntimeError("accepted a damaged matched receipt")

        with redirect_stdout(None):
            rows, timing = evaluate(read())
            assert timing and rates.score(rows)
            assert {r.cycle for r in rows} == set(range(14, 20))
            assert all(r.times["R"] == 4*r.steps for r in rows)
            assert all(r.steps == (33 if r.phase == "M" else 32) for r in rows)
            assert {r.order for r in rows} == {"RPQV", "PVRQ", "VQPR", "QRVP"}
            reject(calibration=sustained.configuration(point).name)
            reject(trial_stderr="unexpected")
            reject(trial_seconds=1)
            reject(build_stderr=build+build)
            reject(build_stderr=build.replace("Used 64 registers, 0 bytes smem", "Used 65 registers, 0 bytes smem"))
            reject(build_stderr=build.replace("17408 bytes smem", "16384 bytes smem"))
            reject(build_stderr=build.replace("0 bytes spill loads\nUsed 43", "4 bytes spill loads\nUsed 43"))
            for old, new in (
                ("KERNEL 1 64 65536 1", "KERNEL 1 63 65536 1"),
                ("KERNEL 3 64 65536 1", "KERNEL 3 64 65536 2"),
                ("ORACLE 23068672 2097152 262144\n", ""),
                ("WARM 0 15E064A8 2", "WARM 0 15E064A9 2"),
                ("WITNESS 1220 0", "WITNESS 1220 1"),
                ("PARITY BLOCK 0 396", "PARITY BLOCK 0 395"),
                ("SENSOR 0 ", "SENSOR 1 "), ("REPLAY 14 ", "REPLAY 15 "),
                ("CROSS 0 ", "CROSS 1 "), (" 4.0000000 ", " NaN "),
                ("MATCH 19 ", "MATCH 18 "), (END, END.replace("480", "479")),
                (SUCCESS, "PASS RING SUSTAINED"),
            ):
                assert old in trial
                reject(trial=trial.replace(old, new, 1))
            first, last = trial.split("REPLAY 17 ", 1)
            drift = read(trial=first+"REPLAY 17 "+last.replace(" 4.0000000 ", " 4.1000000 "))
            assert not evaluate(drift)[1]
            # The paired controls must not pass the same directional timing test.
            # A 2% win against V clears the timing gates but misses the prices.
            null, narrow = trial.splitlines(), trial.splitlines()
            for i, line in enumerate(null):
                if not line.startswith("CROSS "):
                    continue
                fields = line.split()
                fields[4] = str(Decimal(".98")*Decimal(fields[6]))
                narrow[i] = " ".join(fields)
                fields[4:6] = ["4.0", "5.50"]
                fields[7] = "5.58"
                null[i] = " ".join(fields)
            assert not evaluate(read(trial="\n".join(null)))[1]
            weak, timing = evaluate(read(trial="\n".join(narrow)))
            assert timing and not rates.score(weak)
        print("Synthetic matched receipt", point, "passed 144 scored slices",
              "and rejected damage, drift, false control wins and insufficient savings")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all receipt checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("point", choices=tuple(MANIFESTS), nargs="?")
    cli.add_argument("attempt", nargs="?")
    cli.add_argument("--self-test", action="store_true")
    args = cli.parse_args()
    if args.self_test and not (args.point or args.attempt):
        self_test()
    elif not args.self_test and args.point and args.attempt:
        verify(args.point, args.attempt)
    else:
        cli.error("provide POINT ATTEMPT or --self-test")
