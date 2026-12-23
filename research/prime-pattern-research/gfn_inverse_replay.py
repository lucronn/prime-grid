"""Check the three-arm GFN inverse trial, timing gates and zero-balance receipt."""

from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
import re

from gfn_dither_columns_receipt import RACE, positive, times
from gfn_grid_timing import POINTS, exponent_head
from gfn_inverse_t4 import configuration
import gfn_t4


MANIFESTS = {
    # The first archived driver predates disabling abbreviated local CLI flags.
    "four": {"b85ca02f9190fd1b0ac8a26641c3e43509e1c99ff49a9d11134e6a4f3210bd83",
             "a5990bf5aa5972f84ccf47a05bbb646b11ea93265011dcc9db11535e9c709f5e"},
    "one": {"70777b21aa3e35342a46b3005fbef42e7aa8d30369551154ac3909440f404006"},
}
ORDERS = ("012", "210", "120", "021", "201", "102")
KERNELS = (
    (512, 32, "14pair_transform6detail7columnsILb0ELb0E"),
    (512, 32, "14pair_transform6detail7columnsILb1ELb0E"),
    (256, 16, "14pair_transform6detail6middleE"),
    (256, 15, "10pair_carry5carryILb1ELi1E"),
    (256, 15, "10pair_carry5carryILb1ELi3E"),
    (512, 32, "14pair_transform6detail7columnsILb1ELb1E"),
    (256, 15, "11scale_carry5carryILb1ELi1E"),
    (256, 15, "11scale_carry5carryILb1ELi3E"),
)


@dataclass(frozen=True)
class Slice:
    interval: int
    block: int
    order: str
    count: int
    rates: tuple[D, D, D]


@dataclass(frozen=True)
class Result:
    slices: list[Slice]
    draw: dict
    export: dict
    clean: bool
    kernels: tuple[bool, ...] = ()


def check_sources(point, files, manifest):
    digest = sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    if digest not in MANIFESTS[point]:
        raise ValueError("unexpected source bundle")
    head = exponent_head(point)
    header = (files/"quartet_schedule.h").read_text().partition("constexpr Prefix prefix")[2]
    words = (files/"gfn_export_schedule.h").read_text()

    def bits(source, widths):
        numbers = re.findall(r"0x([a-fA-F0-9]+)", source)
        return "".join(format(int(num, 16), f"0{width}b")
                       for num, width in zip(numbers, widths, strict=True))

    start = bits(header.partition(";")[0], [29]+[64]*6)
    full = start[:29]+bits(words, [48]*66)
    if full != f"{head:b}" or not full.startswith(start):
        raise ValueError("independent GFN power disagrees with headers")
    return full


def kernel_status(lines, log):
    """Read all resource records, preserving per-kernel results for multi-arm trials."""
    clean = []
    for index, (threads, kib, prefix) in enumerate(KERNELS):
        line = next(lines)
        tag, number, regs, local, shared, active = line.split()
        regs, local, shared, active = map(int, (regs, local, shared, active))
        if (tag, number) != ("KERNEL", str(index)) or not 0 < regs <= 255:
            raise ValueError("invalid kernel or register count")
        if shared != kib*1024 or local < 0:
            raise ValueError("invalid memory declaration")
        per_block = threads*8*((regs+7)//8)
        if not 0 < active <= min(1024//threads, 65536//shared, 65536//per_block):
            raise ValueError("impossible T4 occupancy")
        pattern = (r"Function properties for _ZN"+prefix+r"\w*\s*\n"
                   r"\s*(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads")
        counters, = re.findall(pattern, log)
        clean.append(not local and not any(map(int, counters)))
        print(line, "stack and spills", *counters)
    return tuple(clean)


def resources(lines, log):
    return all(kernel_status(lines, log))


def measurements(point, report, bits):
    d, shift, reverse, _ = POINTS[point]
    identity = dict(odd=d, shift=shift, reverse=reverse, witness=3, calibration="gfn-inverse-"+point)
    for key, value in identity.items():
        if type(report.get(key)) is not type(value) or report[key] != value:
            raise ValueError("incorrect trial identity")
    rows = report["trial"].splitlines()
    if report["trial_stderr"] or len(rows) != 119 or rows[-1] != "PASS INVERSE":
        raise ValueError("incomplete trial or unexpected output")
    if rows[0] != f"DEVICE Tesla T4 7.5 D {d} W 3":
        raise ValueError("incorrect GPU or grid")
    lines = iter(rows[1:-1])
    clean = resources(lines, report["build_stderr"])
    draws, exports = {}, {}
    spent = D(0)

    def record(label, n, repeat=1):
        nonlocal spent
        values = times(next(lines), label, n)
        spent += repeat*sum(values)
        return values

    def export(interval, block):
        exports[interval, block] = record(f"EXPORT {interval} {block}", 3)

    def prepare(interval):
        draw, *refresh = record(f"DRAW {interval}", 4)
        draws[interval] = tuple(draw+ms for ms in refresh)
        export(interval, -1)

    export(-1, 0)
    prepare(-1)
    for block in (27, 28, 29):
        export(-1, block)
    prefix = int(bits[:29], 2)
    if next(lines) != f"START {prefix:08X} GMP 0 27 28 DAMAGE 16 4194304":
        raise ValueError("incorrect seed, prefix or controls")
    prepare(0)
    prepare(1)
    order = [(j^(block&1)^reverse, block) for block in range(4) for j in (0, 1)]
    order += [(2, block) for block in range(4, 8)]
    slices = []
    for interval, block in order:
        if (interval, block) == (2, 4):
            prepare(2)
        plain = interval == 1
        count = 384+int(block == 3) if plain else 396
        start = 29+396*block
        triples = 0 if plain else bits[start:start+396].count("1")
        record(f"BLOCK {interval} {block} {count} {triples}", 1, count)
        backwards = (block+int(interval != 0)+reverse) % 2
        for part in range(6):
            length = count//6+(count % 6 if part == 5 else 0)
            index = 5-part if backwards else part
            rates = record(f"SLICE {part} {index} {length}", 3, length)
            slices.append(Slice(interval, block, ORDERS[index], length, rates))
        export(interval, block)

    if next(lines, None) is not None or spent > 1000*positive(str(report["trial_seconds"])):
        raise ValueError("inconsistent timing totals")
    if [sum(s.count for s in slices if s.interval == i) for i in range(3)] != [1584, 1537, 1584]:
        raise ValueError("incomplete test trajectory")
    return Result(slices, draws, exports, clean)


def totals(rows):
    return tuple(sum(s.count*s.rates[i] for s in rows) for i in range(3))


def mean_rates(rows):
    length = sum(s.count for s in rows)
    return tuple(time/length for time in totals(rows))


def evaluate(result):
    rows = result.slices
    intervals = [[s for s in rows if s.interval == i] for i in range(3)]
    passed = result.clean

    def compare(label, values, controls=(0, 1)):
        nonlocal passed
        gains = [100*(1-values[2]/values[i]) for i in controls]
        print(label, "ms", *(round(x, 7) for x in values), "% saved", *(round(x, 6) for x in gains))
        passed &= min(gains) > 0

    compare("Arithmetic", totals(rows))
    compare("Mixed", mean_rates(intervals[0]+intervals[2]))
    compare("Plain", mean_rates(intervals[1]))
    compare("Continuation", mean_rates(intervals[2]))
    for arm in (0, 1):
        for earlier in (True, False):
            group = [s for s in rows if (s.order.index("2") < s.order.index(str(arm))) == earlier]
            assert len(group) == 36
            compare(f"Scaled before {arm} = {earlier}", totals(group), (arm,))
        print("Wins vs", arm, sum(s.rates[2] < s.rates[arm] for s in rows), "of", len(rows))

    peak_draw = max(map(max, result.draw.values()))
    peak_export = max(map(max, result.export.values()))
    print("Peak preparation and export ms", peak_draw, peak_export)
    charged, common = [], []
    for arm, time in enumerate(totals(rows)):
        extra = sum(result.draw[i][arm]+result.export[i, last][arm]
                    for i, last in enumerate((3, 3, 7)))
        charged.append(time+extra)
        common.append(time+3*(peak_draw+peak_export))
    compare("Actual charges", charged)
    compare("Common peaks", common)
    first = mean_rates(intervals[2][:12])
    last = mean_rates(intervals[2][12:])
    change = [100*(b/a-1) for a, b in zip(first, last, strict=True)]
    print("Late drift %", *(round(x, 6) for x in change), "flag", max(map(abs, change)) > 2)
    for i, group in enumerate(intervals):
        for block in sorted({s.block for s in group}):
            values = mean_rates([s for s in group if s.block == block])
            print("Interval and block", i, block, "mean rates ms", *(round(v, 7) for v in values))
    print("Passed timing and resource gates", passed)
    return passed


def replay(point, attempt):
    trial = configuration(point)
    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    if receipt["zero_balance"] is not True or ledger["initial_balance"] or ledger["metered"]:
        raise ValueError("expected a free run")
    print(point, attempt, "SHA256", receipt["report_sha256"])
    print("Build, trial, receipt, idle s", round(report["build_seconds"], 3),
          round(report["trial_seconds"], 3), round(receipt["received"]-receipt["started"], 3),
          round(receipt["released"]-receipt["started"], 3))
    print("Meter checks, peak CU/h, estimated and metered CU", len(receipt["meter_checks"]),
          receipt["peak_rate"], round(ledger["elapsed_estimate"], 6), ledger["metered"])
    bits = check_sources(point, folder/"source", report["source"])
    return measurements(point, report, bits)


def calibrated(results):
    """Use absolute maxima and separate transfer ratios for each measured interval."""
    import gfn_inverse_price as pricing

    rates = [[], [], []]
    for intervals, phase in (((0, 2), 0), ((1,), 1)):
        stats = []
        for result in results:
            for interval in intervals:
                rows = [s for s in result.slices if s.interval == interval]
                blocks = [mean_rates([s for s in rows if s.block == index])
                          for index in sorted({s.block for s in rows})]
                assert len(blocks) == 4
                peaks = tuple(map(max, zip(*blocks, strict=True)))
                stats.append((peaks, mean_rates(rows)))
        for arm, reference in enumerate((pricing.ORIGINAL, pricing.ROUNDED)):
            rates[arm].append(max(reference[phase], max(p[arm] for p, _ in stats)))
        absolute = max(p[2] for p, _ in stats)
        transferred = max(rates[arm][phase]*price[2]/price[arm]
                          for stat in stats for price in stat for arm in (0, 1))
        rates[2].append(max(absolute, transferred))
    draw = max(pricing.DRAW_MS, *(max(map(max, r.draw.values())) for r in results))
    export = max(pricing.EXPORT_MS, *(max(map(max, r.export.values())) for r in results))
    pricing.compare(*rates, draw, export)
    for case in pricing.campaigns():
        costs = [case.price(*rate, draw, export).total for rate in rates]
        prior = case.price(*pricing.ORIGINAL).total
        print("Density, change from published budget, below both controls",
              case.density, round(costs[2]-prior, 6), costs[2] < min(costs[:2]))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("point", choices=POINTS)
    parser.add_argument("attempt")
    parser.add_argument("--replication", help="second, shift-one receipt after a shift-four pass")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with localcontext() as context:
        context.prec = 60
        first = replay(args.point, args.attempt)
        passed = evaluate(first)
        if args.replication:
            if not passed or args.point != "four":
                raise ValueError("replication requires a successful shift-four run")
            second = replay("one", args.replication)
            if evaluate(second):
                calibrated([first, second])
