"""Verify the d=538 ordinary-reference T4 replay and complete-block timings."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, InvalidOperation, localcontext
import json
import re

import gmpy2 as mp

import gfn_discovery_match_rates as rates
import gfn_discovery_match_receipt as matched
import gfn_discovery_ordinary as ordinary
from gfn_discovery_ordinary_t4 import configuration
from gfn_grid_timing import exponent_head
from gfn_ring_chain_replay import RACE
import gfn_ring_sustained_replay as sustained
import gfn_t4
from gfn_warp_replay import receipt_parser
from gfn_warp_vector_replay import ORDERS, Slice


MANIFESTS = {"four": {"3325be77b5babc3ecfed7725ee5f8405df7ab06a69659ae474d77f364757d731"}}
SUCCESS = "PASS DISCOVERY ORDINARY"
SCORED = (0, 1, 2, 3, 0, 2)


def check_header(header):
    """Enclose the full exponent independently of the logarithmic schedule generator."""
    if header != ordinary.schedule():
        raise ValueError("incorrect d=538 exponent or shifted witness")
    recorded, = re.findall(r'constexpr char exponent_bits\[\] = "([01]+)";', header)
    divisor = 2*(ordinary.BASE//538)**2*269**5
    for rounding in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=1408, round=rounding):
            exponent = mp.mpfr(ordinary.BASE)**(1 << 21)/divisor
            mantissa, shift = exponent.as_mantissa_exp()
            width = mantissa.bit_length()
            assert width+shift == 332_716_830
            assert recorded == bin(int(mantissa) >> (width-1217))[2:]
    assert int(recorded[:29], 2) == 0x1999FB1F and recorded[29:425].count("1") == 196
    return recorded


def grouped_slices(record, phase, index, count, reverse):
    """Each arm keeps its position through all twelve slices in a phase."""
    assert not reverse and count == 12*(33-phase)
    rotation = index if index < sustained.WARMUP else SCORED[index-sustained.WARMUP]
    row = (rotation+phase) % 4
    length = count//12
    # The shared timing gates use logical cycles 4..9 for physical rounds 14..19.
    cycle = index-sustained.WARMUP+4
    for part in range(12):
        values = record(f"CROSS {part} {row} {length}", 4, length)
        yield Slice(phase, cycle, part, ORDERS[row], length, values)


def measurements(point, report, bits, parity_bits):
    for key, value in configuration(point).identity.items():
        if type(report.get(key)) is not type(value) or report[key] != value:
            raise ValueError("wrong ordinary trial identity")
    regs = matched.native(report["build_stderr"])
    prefix = f"{int(parity_bits[:29], 2):08X}"
    triples = parity_bits[29:425].count("1")
    expected = [
        "DEVICE Tesla T4 7.5 40 1",
        f"PARITY KERNEL 1 {regs[0]} 65536 1",
        f"PARITY KERNEL 3 {regs[1]} 65536 1",
        "WITNESS 3284 1", f"WARM 0 {prefix} 3",
        "WITNESS 3292 0", f"WARM 1 {prefix} 3",
        f"CHAIN START {prefix} 28 23068672 2097152 7",
        f"PARITY BLOCK 0 396 {triples}", "PARITY BLOCK 1 384 0",
        "ORDINARY START 538 12 2097152", "ORDINARY WARM 28 2",
        f"ORDINARY MATCH 0 396 {triples}", "ORDINARY MATCH 1 384 0",
        "ORDINARY END 808 4",
    ]
    lines = report["trial"].splitlines()
    stop = next(i for i, line in enumerate(lines) if line.startswith("SENSOR "))
    start = stop-len(expected)
    if lines[start:stop] != expected:
        raise ValueError("incorrect parity warmup, resources or ordinary reference")
    if lines[-2:] != [matched.END, SUCCESS]:
        raise ValueError("incomplete ordinary replay")
    # Keep the original V schedule and all control events intact.
    original = sustained.configuration(point)
    cleaned = lines[:start]+lines[stop:-2]+[original.success]
    legacy = dict(report, trial="\n".join(cleaned), calibration=original.name)
    run = sustained.read_run(point, legacy, bits, replay_slices=grouped_slices)
    if not run.result.clean or run.active < 3 or run.column_blocks < 2:
        raise ValueError("control kernel resource failure")
    return run


def validated_run(point, attempt):
    if not __debug__:
        raise RuntimeError("enable all receipt checks")
    if point != "four":
        raise ValueError("ordinary replay requires shift four")
    trial = configuration(point)
    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    if receipt["zero_balance"] is not True or ledger["metered"] != 0:
        raise ValueError("expected a zero-balance trial with zero metered usage")
    print(point, folder.name, "report", receipt["report_sha256"], "meter checks",
          len(receipt["meter_checks"]), "build and trial seconds",
          report["build_seconds"], report["trial_seconds"])
    parser = receipt_parser(configuration, MANIFESTS)
    sources = folder/"source"
    bits = parser.check_sources(point, sources, report["source"])
    if (sources/"gfn_discovery_ordinary_constants.h").read_text() != ordinary.constants():
        raise ValueError("incorrect ordinary primes, field scales or radix")
    parity_bits = check_header((sources/"parity_schedule.h").read_text())
    with localcontext() as context:
        context.prec = 60
        return measurements(point, report, bits, parity_bits)


def verify(point, attempt):
    run = validated_run(point, attempt)
    with localcontext() as context:
        context.prec = 60
        rows, timing = matched.evaluate(run)
        price = rates.score(rows)
    if not (timing and price):
        raise SystemExit("Ordinary trial failed a timing or campaign gate")


def fixture():
    """Reuse the archived V chronology with a synthetic grouped parity arm."""
    report = matched.fixture("four")
    report["calibration"] = configuration("four").name
    lines = report["trial"].splitlines()
    start = lines.index("DEVICE Tesla T4 7.5 40 1")
    stop = next(i for i, line in enumerate(lines) if line.startswith("SENSOR "))
    lines[start+3:stop] = [
        "WITNESS 3284 1", "WARM 0 1999FB1F 3", "WITNESS 3292 0", "WARM 1 1999FB1F 3",
        "CHAIN START 1999FB1F 28 23068672 2097152 7",
        "PARITY BLOCK 0 396 196", "PARITY BLOCK 1 384 0",
        "ORDINARY START 538 12 2097152", "ORDINARY WARM 28 2",
        "ORDINARY MATCH 0 396 196", "ORDINARY MATCH 1 384 0", "ORDINARY END 808 4",
    ]
    rotations = ("01230123012301012302", "12301230123012123013")
    for i, line in enumerate(lines):
        if line.startswith("REPLAY "):
            _, cycle, phase, _, _ = line.split()
            row = rotations[int(phase)][int(cycle)]
        elif line.startswith("CROSS "):
            fields = line.split()
            fields[2] = row
            lines[i] = " ".join(fields)
    lines[-1] = SUCCESS
    report["trial"] = "\n".join(lines)
    return report


def self_test():
    bits = f"{exponent_head('four'):03197b}"
    header = ordinary.schedule()
    parity_bits = check_header(header)
    for damaged in (header.replace(parity_bits, parity_bits[:-1]+"1"),
                    header.replace("witness_parity = 1", "witness_parity = 0")):
        try:
            check_header(damaged)
        except ValueError:
            continue
        raise RuntimeError("accepted a damaged d=538 exponent or witness")
    report = fixture()
    trial = report["trial"]
    build = report["build_stderr"]

    def read(**changes):
        return measurements("four", dict(report, **changes), bits, parity_bits)

    def reject(**changes):
        try:
            read(**changes)
        except (AssertionError, InvalidOperation, StopIteration, ValueError):
            return
        raise RuntimeError("accepted a damaged ordinary receipt")

    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        rows, timing = matched.evaluate(read())
        assert timing and rates.score(rows)
        assert {r.cycle for r in rows} == set(range(14, 20))
        assert all(r.times["R"] == 4*r.steps for r in rows)
        for phase in "MP":
            orders = [r.order for r in rows if r.phase == phase]
            assert len(orders) == 72 and len(set(orders)) == 4
            assert all(len(set(orders[i:i+12])) == 1 for i in range(0, 72, 12))
        reject(calibration=matched.configuration("four").name)
        reject(trial_stderr="unexpected")
        reject(trial_seconds=1)
        reject(build_stderr=build+build)
        reject(build_stderr=build.replace("Used 64 registers, 0 bytes smem",
                                          "Used 65 registers, 0 bytes smem"))
        for old, new in (
            ("KERNEL 1 64 65536 1", "KERNEL 1 63 65536 1"),
            ("WITNESS 3284 1", "WITNESS 3284 0"),
            ("WITNESS 3292 0", "WITNESS 3292 1"),
            ("WARM 0 1999FB1F 3", "WARM 0 1999FB1F 2"),
            ("WARM 1 1999FB1F 3", "WARM 1 15E064A8 3"),
            ("PARITY BLOCK 0 396 196", "PARITY BLOCK 0 396 200"),
            ("ORDINARY START 538 12", "ORDINARY START 538 11"),
            ("ORDINARY WARM 28 2\n", ""),
            ("ORDINARY MATCH 0 396 196", "ORDINARY MATCH 0 396 195"),
            ("ORDINARY MATCH 1 384 0\n", ""),
            ("ORDINARY END 808 4", "ORDINARY END 807 4"),
            ("SENSOR 0 ", "SENSOR 1 "), ("REPLAY 14 ", "REPLAY 15 "),
            ("CROSS 1 0 33", "CROSS 1 1 33"), ("CROSS 11 1 32", "CROSS 11 0 32"),
            (" 4.0000000 ", " NaN "), ("MATCH 19 ", "MATCH 18 "),
            (matched.END, matched.END.replace("480", "479")), (SUCCESS, matched.SUCCESS),
        ):
            assert old in trial
            reject(trial=trial.replace(old, new, 1))
        # Round 19 deliberately uses rotation 2 instead of continuing 0,1,2,3.
        early, late = trial.split("REPLAY 19 0 ", 1)
        assert late.count(" 2 33 ") == 12
        reject(trial=early+"REPLAY 19 0 "+late.replace(" 2 33 ", " 1 33 "))
        first, last = trial.split("REPLAY 17 ", 1)
        drift = read(trial=first+"REPLAY 17 "+last.replace(" 4.0000000 ", " 4.1000000 "))
        assert not matched.evaluate(drift)[1]
        # A raw 2% gain against V clears timing but misses the campaign gate.
        narrow = trial.splitlines()
        for i, line in enumerate(narrow):
            if line.startswith("CROSS "):
                fields = line.split()
                fields[4] = str(Decimal(".98")*Decimal(fields[6]))
                narrow[i] = " ".join(fields)
        weak, timing = matched.evaluate(read(trial="\n".join(narrow)))
        assert timing and not rates.score(weak)
    print("Synthetic ordinary receipt passed 40 complete blocks, 480 slices and 144 scored slices",
          "and rejected damage, drift and insufficient savings")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all receipt checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("point", choices=("four",), nargs="?")
    cli.add_argument("attempt", nargs="?")
    cli.add_argument("--self-test", action="store_true")
    args = cli.parse_args()
    if args.self_test and not (args.point or args.attempt):
        self_test()
    elif not args.self_test and args.point and args.attempt:
        verify(args.point, args.attempt)
    else:
        cli.error("provide four ATTEMPT or --self-test")
