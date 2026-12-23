"""Check weighted compact and original ring intervals on independently allocated T4s."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
from functools import partial
from io import StringIO
import json
import re

from gfn_floor_interval_t4 import configuration
from gfn_floor_split_t4 import configuration as split_configuration
from gfn_ring_duplex_replay import require_independent
import gfn_ring_interval_replay as interval
import gfn_ring_sustained_replay as sustained
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements


MANIFESTS = {
    "one": {"886f5f0ec88af50a0a0a843a3ef1561fe374607a8960e2cbc553c78a46a8d902"},
    "four": {"17590ae21a18a468e5a513465c6209c27a95be91e74c86a4f986db194df5b79d"},
}
SPLIT_MANIFESTS = {
    "one": {"e60f3ce904bd1f8ec1e1ad16ef3ccf8c491b6534e70bca85728e5de7769773cc"},
    "four": {"899a8eddd9c1cc281604a4c56eecfcc52463438ef60ee541c5da9843bd31f55c"},
}
parser = receipt_parser(configuration, MANIFESTS)
base = sustained.parser.KERNELS
parser.KERNELS = base + tuple(
    (threads, kib, symbol.replace("10oct_detail", "12floor_detail")
                         .replace("9oct_carry", "11floor_carry")
                         .replace("4ring8pipeline", "10floor_ring8pipeline"))
    for threads, kib, symbol in base[5:12]
)


split_parser = receipt_parser(split_configuration, SPLIT_MANIFESTS)
split_parser.KERNELS = parser.KERNELS[:17]
static_status = split_parser.kernel_status


def split_status(lines, log):
    """The last two kernels opt in to 64 KiB dynamically, outside the static reports."""
    clean = static_status(lines, log)
    for multiplier in (1, 3):
        prefix = f"_ZN10floor_ring8pipelineILi{multiplier}EEE"
        pattern = (r"Function properties for "+prefix+r"\w*\s*\n"
                   r"\s*(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads\n"
                   r"[^\n]*Used (\d+) registers,([^\n]*)")
        (stack, stores, loads, registers, rest), = re.findall(pattern, log)
        if any(map(int, (stack, stores, loads))) or not 0 < int(registers) <= 64:
            raise ValueError("split kernel register or spill limit")
        if re.findall(r"(\d+) bytes smem\b", rest) not in ([], ["0"]):
            raise ValueError("unexpected static storage in split kernel")
        line = next(lines)
        if line != f"SPLIT {multiplier} 75 {registers} 0 0 1024 1 65536":
            raise ValueError("split kernel resource mismatch")
        print(line, "stack and spills", stack, stores, loads)
    return (*clean, True, True)


def resources(report, reader=parser):
    """Match each native register and static shared count to its runtime record."""
    pattern = (r"Function properties for _ZN(\w+)\s*\n[^\n]*\n"
               r"[^\n]*Used (\d+) registers,[^\n]*?(\d+) bytes smem\b")
    native = re.findall(pattern, report["build_stderr"])
    lines = report["trial"].splitlines()[1:1+len(reader.KERNELS)]
    active = []
    for (_, _, prefix), line in zip(reader.KERNELS, lines, strict=True):
        info, = [row for row in native if row[0].startswith(prefix)]
        _, _, registers, _, shared, blocks = line.split()
        if (registers, shared) != info[1:]:
            raise ValueError("compiler and runtime disagree on "+prefix)
        active.append(int(blocks))
    if active[10:12] != [2, 2] or (reader is parser and active[17:19] != [2, 2]):
        raise ValueError("insufficient cooperative grid residency")
    return active


def read_run(point, report, bits, *, reader=parser):
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("invalid sensor record")
        clock, temp = map(int, match.groups())
        if not (1 <= clock <= 3000 and 0 <= temp <= 120):
            raise ValueError("invalid clock or temperature")
        readings[index, phase] = clock, temp

    assert (interval.WARMUP, interval.ROUNDS) == (4, 12)
    result = measurements(point, report, bits, reader=reader, damage=18, cycles=interval.ROUNDS,
                          replay_slices=interval.interval, reference_blocks=4, sensor=sensor,
                          full_intervals=True)
    assert len(readings) == len(result.slices) == 24 and len(result.kernels) == 19
    assert len(report["trial"].splitlines()) == 192
    active = resources(report, reader)
    for start, end in ((0, 4), (4, 8), (8, 12)):
        clocks, temps = zip(*(readings[i, phase] for i in range(start, end) for phase in (0, 1)))
        print("Rounds", start, end-1, "MHz", min(clocks), max(clocks), "C", min(temps), max(temps))
    middle = min(active[7], active[14])
    columns = min(active[5:7]+active[12:14])
    return sustained.Run(result, middle, columns, readings)


parser.measurements = read_run
split_parser.kernel_status = split_status
split_parser.measurements = partial(read_run, reader=split_parser)


def replay(point, attempt, reader=parser):
    run = reader.replay(point, attempt)
    folder = reader.RACE/("cuda-"+reader.configuration(point).name)/attempt
    receipt, = json.loads((folder/"budget.json").read_bytes())["history"]
    if receipt["attempt"] != attempt:
        raise ValueError("unexpected receipt ID")
    return run, receipt


def compare(runs):
    """Reuse the full interval tariff, where the second arm now uses a weighted inverse."""
    output = StringIO()
    with redirect_stdout(output):
        passed = interval.compare(runs)
    print(output.getvalue().replace("Split mixed", "Weighted compact mixed"), end="")
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("one")
    cli.add_argument("--split", action="store_true", help="use the split-column weighted trial")
    cli.add_argument("--replication")
    args = cli.parse_args()
    reader = split_parser if args.split else parser
    with localcontext() as decimal:
        decimal.prec = 60
        print("O original ring, V weighted inverse with compact interior and strict exit on",
              "split columns" if args.split else "ordinary columns")
        first, receipt = replay("one", args.one, reader)
        passed = interval.evaluate(first)
        passed &= compare([first])
        print("Shift one qualifies for replication", passed)
        if args.replication:
            if not passed or args.replication == args.one:
                cli.error("replication requires a first pass and a distinct receipt")
            second, replica = replay("four", args.replication, reader)
            require_independent(receipt, replica)
            replicated = interval.evaluate(second)
            replicated &= compare([second])
            replicated &= compare([first, second])
            print("Replicated timing and price gates pending independent audit", replicated)
