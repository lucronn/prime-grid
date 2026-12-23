"""Exercise the parity interval receipt gates with synthetic timings and damaged records."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal, localcontext
from pathlib import Path
import re
from unittest.mock import patch

from gfn_grid_timing import POINTS, exponent_head
from gfn_skip_interval_replay import compare, interval, parser
from gfn_t4 import sources


def kernels(log, reader=parser):
    """Use native resources when supplying a compiled bundle, otherwise build a stub log."""
    lines = []
    entries = []
    for index, (threads, kib, prefix) in enumerate(reader.KERNELS):
        if log is None:
            registers = 64 if threads == 512 else 72
            entry = (f"Function properties for _ZN{prefix}test\n"
                     "    0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                     f"    Used {registers} registers, {kib*1024} bytes smem\n")
        else:
            entry, = re.findall(r"Function properties for _ZN"+prefix+r"\w*\s*\n[^\n]*\n[^\n]*", log)
            registers = int(re.search(r"Used (\d+) registers", entry)[1])
        per_block = threads * ((registers+7)//8*8)
        blocks = min(1024//threads, 64//kib, 65536//per_block)
        lines.append(f"KERNEL {index} {registers} 0 {kib*1024} {blocks}")
        entries.append(entry)
    return lines, entries


def fixture(point, bits, kernel_lines, log, reader=parser):
    trial = reader.configuration(point)
    odd, _, reverse, _ = POINTS[point]
    lines = [f"DEVICE Tesla T4 7.5 D {odd} W 3", *kernel_lines]
    spent = Decimal(0)

    def timed(label, values, count=1):
        nonlocal spent
        lines.append(label + " " + " ".join(f"{v:.7f}" for v in values))
        spent += count*sum(values)

    def export(phase, block):
        timed(f"EXPORT {phase} {block}", (3, 4, 5))

    def prepare(phase):
        timed(f"DRAW {phase}", (17, 2, 3, 4))
        export(phase, -1)

    export(-1, 0)
    prepare(-1)
    for block in (27, 28, 29):
        export(-1, block)
    lines.append(f"START {int(bits[:29],2):08X} GMP 0 27 28 DAMAGE 20 4194304")
    prepare(0)
    prepare(1)
    timed("BRIDGE 0", (2,))
    timed("BRIDGE 1", (3+reverse,))
    for block in range(4):
        start = 29+396*block
        for visit in (0, 1):
            phase = (block+visit+reverse) % 2
            count = (384, 384, 384, 385)[block] if phase else 396
            triples = 0 if phase else bits[start:start+396].count("1")
            timed(f"BLOCK {phase} {block} {count} {triples}", (7,), count)
            for part in range(6):
                order = 5-part if (block+phase+reverse) % 2 else part
                length = count//6 + (count%6 if part == 5 else 0)
                timed(f"SLICE {part} {order} {length}", (6, 7, 5), length)
            export(phase, block)

    for index, first_arm in enumerate("011001101001"):
        for visit in (0, 1):
            phase = (visit+index+reverse) % 2
            count = 1537 if phase else 1584
            triples = 0 if phase else bits[29:1613].count("1")
            lines.append(f"SENSOR {index} {phase} 720 76")
            lines.append(f"REPLAY {index} {phase} {count} {triples}")
            first = (int(first_arm)+phase+1-reverse) % 2
            timed(f"INTERVAL {first} {count}", (6, 5), count)
            lines.append(f"MATCH {index} {phase}")
    lines.append(trial.success)
    return dict(trial.identity, trial="\n".join(lines), trial_stderr="", build_stderr=log,
                trial_seconds=spent/1000)


def controls(point, folder, reader=parser):
    bits = f"{exponent_head(point):b}"
    assert len(bits) == 3197 and bits[29:1613].count("1") == {"one":784, "four":796}[point]
    log = None
    if folder is not None:
        root = folder/point
        trial = reader.configuration(point)
        hashes = sources(root, trial.files)
        assert reader.check_sources(point, root, hashes) == bits
        log = (root/"full_compiler.txt").read_text()
    kernel_lines, entries = kernels(log, reader)
    report = fixture(point, bits, kernel_lines, log or "".join(entries), reader)
    lines = report["trial"].splitlines()
    assert len(lines) == 194
    run = reader.measurements(point, report, bits)
    assert interval.evaluate(run)
    assert sum(row.count for row in run.result.slices if row.index >= 4) == 24968
    assert run.bridge == (2, 3+POINTS[point][2])
    rejected = 0

    def reject(**changes):
        nonlocal rejected
        try:
            variant = reader.measurements(point, dict(report, **changes), bits)
        except (ValueError, StopIteration):
            pass
        else:
            assert not interval.evaluate(variant), f"accepted damage control {rejected+1}"
        rejected += 1

    def wrong_line(index, new):
        altered = lines.copy()
        altered[index] = new
        reject(trial="\n".join(altered))

    for i in range(len(lines)):
        wrong_line(i, "MALFORMED")
    for i, entry in enumerate(entries):
        for phrase in ("bytes stack frame", "bytes spill stores", "bytes spill loads"):
            damaged = entry.replace("0 "+phrase, "4 "+phrase)
            assert damaged != entry
            reject(build_stderr=report["build_stderr"].replace(entry, damaged))
        fields = lines[i+1].split()
        for position in (2, 3, 4, 5):
            changed = fields.copy()
            changed[position] = str(int(fields[position])+1)
            wrong_line(i+1, " ".join(changed))
        if i in (5, 6, 7, 10, 11, 12, 13, 14, 17, 18):
            wrong_line(i+1, " ".join(fields[:-1]+[str(int(fields[-1])-1)]))

    bridge = lines.index("BRIDGE 0 2.0000000")
    for value in ("0.0000000", "-1.0000000", "NaN", "Inf", "1", "2.0000000 1", "3.0000000"):
        wrong_line(bridge, "BRIDGE 0 "+value)
    for index in (bridge-1, bridge, bridge+1):
        swapped = lines.copy()
        swapped[index], swapped[index+1] = swapped[index+1], swapped[index]
        reject(trial="\n".join(swapped))
    reject(trial=report["trial"].replace("DAMAGE 20", "DAMAGE 18"))
    reject(trial_seconds=report["trial_seconds"]-Decimal(".001"))
    reject(trial=report["trial"].replace("6.0000000 5.0000000", "6.0000000 6.0000000"),
           trial_seconds=700)
    reject(trial=report["trial"].replace("INTERVAL 1 1584", "INTERVAL 0 1584"))
    reject(trial_stderr="unexpected diagnostic")
    reject(shift=0)
    return run, rejected


def price_checks(runs):
    """Confirm the conversion surcharge survives the fee floor and pooled pricing."""
    with patch.object(interval.cost, "prices", wraps=interval.cost.prices) as prices:
        assert compare(runs)
        frozen, original, changed, stress = [call.args for call in prices.call_args_list]
        assert frozen == interval.cost.REFERENCE
        assert original[2] == max(interval.cost.REFERENCE[2], Decimal(21))
        assert changed[2] == stress[2] == original[2]+max(max(r.bridge) for r in runs)
        assert original[3] == changed[3] == stress[3] == max(interval.cost.REFERENCE[3], Decimal(5))
    assert not compare([replace(runs[0], bridge=(Decimal(5000), Decimal(1)))])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all fixture checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folder", nargs="?", type=Path,
                     help="compiled one/ and four/ bundles with full_compiler.txt")
    cli.add_argument("--slope", action="store_true", help="compact parity row trial")
    args = cli.parse_args()
    reader = parser
    if args.slope:
        from gfn_skip_slope_replay import parser as reader
    with localcontext() as context:
        context.prec = 60
        samples = []
        for point in POINTS:
            with redirect_stdout(None):
                run, count = controls(point, args.folder, reader)
                price_checks([run])
            print(point, "synthetic lines 194, rejected controls", count)
            samples.append(run)
        with redirect_stdout(None):
            price_checks(samples)
        print("Synthetic timing and bridge price checks passed for separate and pooled inputs")
