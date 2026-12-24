"""Compare radix-8, radix-16 and hybrid passes against scalar linear mode 2."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import gfn_family_four_sign_seam as seam


def build_source(directory, ends):
    """Keep the original direct oracle and state checks in the temporary driver."""
    root = seam.SOURCE.resolve().parent
    source = seam.SOURCE.read_text()
    replacements = [
        ('#include "gfn_family_four_sign_seam.h"',
         f'#include "{root}/gfn_family_four_sign_seam.h"'),
        ('#include "gfn_family_four_sign_linear.h"',
         f'#include "{root}/gfn_family_four_sign_linear.h"\n'
         f'#include "{root}/gfn_family_four_sign_passes.h"'),
        ("chain.step(triple, !next, mode, &active);",
         "sign_passes::step(chain, triple, !next, mode, &active);"),
        ("chain.run(series, mode);", "sign_passes::run(chain, series, mode);"),
        ("const int block = full ? 6 : 4, rounds = full ? 12 : (linear ? 6 : 8);",
         "const int block = 4, rounds = full ? 12 : 8;"),
        ("const int arms = full ? 2 : (linear ? 3 : 4);", "const int arms = full ? 2 : 4;"),
        ("chosen <= (linear ? 2 : 3)", "chosen <= 3"),
        ("reverse != (i >= rounds/2)", "reverse != (!full && i >= rounds/2)"),
        ("Time setup, initial, checkpoints;",
         "Time setup, initial;\n    std::vector<Time> checkpoints(arms);"),
        ("checkpoints.measure(", "checkpoints[arm].measure("),
        ("{setup, extra, initial, checkpoints}) print_time(t);",
         "{setup, extra, initial}) print_time(t);\n    for (const Time& t : checkpoints) print_time(t);"),
        ("for (int mode = 0; mode < 3; ++mode)", "for (int mode = 0; mode < 4; ++mode)"),
        ("(linear ? 96 : 32)", "(linear ? 128 : 32)"),
    ]
    for old, new in replacements:
        assert source.count(old) == 1, old
        source = source.replace(old, new)
    if ends:
        assert source.count("sign_passes::") == 2
        source = source.replace("sign_passes::", "sign_ends::")
        source = source.replace("gfn_family_four_sign_passes.h", "gfn_family_four_sign_ends.h")
    target = directory/"passes.cpp"
    target.write_text(source)
    return target


def prefix(z, full):
    length = 30+4*(12 if full else 8)
    values = [seam.scalar_prefix(z, seam.STEPS+extra) for extra in (193, 321)]
    assert values[0] == values[1]
    shift, value = values[0]
    value >>= seam.STEPS+1-length
    assert value.bit_length() == length+1
    print("Exponent bits, scalar, leading integer", shift+1, z, value)
    return bin(value)[3:]


def report(title, totals):
    print(title, "CPU/wall seconds", *totals.flatten())
    print("Reduction % vs mode 0", *(100*(1-totals[1:]/totals[0])).flatten())


def summarize(lines, job, ticks):
    case, z, n, chosen, reverse = job
    full = n == seam.TARGET
    modes = (0, chosen) if full else (0, 1, 2, 3)
    arms, rounds = len(modes), 12 if full else 8
    costs = np.zeros((rounds, arms, 2))
    leads = np.zeros(rounds, dtype=int)
    positions = np.zeros((arms, arms), dtype=int)
    print("Case, scalar, words, modes", case[2], z, n, modes)
    for i in range(rounds):
        tag, index, *items = next(lines).split()
        assert tag == "block" and int(index) == i and len(items) == 3*arms
        order = [(i+j) % arms for j in range(arms)]
        if bool(reverse) != (not full and i >= rounds//2):
            order.reverse()
        leads[i] = order[0]
        for j, arm in enumerate(order):
            mode, cpu, wall = map(int, items[3*j:3*j+3])
            assert mode == modes[arm] and min(cpu, wall) > 0
            positions[arm, j] += 1
            costs[i, arm] = cpu/ticks, wall/1e9
        print("Block, order, CPU/wall in mode order", i, [modes[a] for a in order],
              *costs[i].flatten())
    assert (positions == rounds//arms).all()
    tag, size, active, *times = next(lines).split()
    assert tag == "done" and int(size) == n and int(active) > .99*n
    assert len(times) == 2*(3+arms)
    overhead = np.asarray(times, dtype=float).reshape(-1, 2)/(ticks, 1e9)
    assert (overhead >= 0).all() and (overhead[3:] > 0).all()
    print("Active, setup, extra, 30-step warmup CPU/wall", active, *overhead[:3].flatten())
    print("Halfway restart by mode CPU/wall", *overhead[3:].flatten())
    totals = costs.sum(axis=0)
    charged = totals+overhead[:3].sum(axis=0)+overhead[3:]
    report("Measured blocks", totals)
    report("Including setup, warmup and own restart", charged)
    wins = (costs[:, 1:] < costs[:, :1]).sum(axis=0)
    print("Paired wins CPU/wall", *wins.flatten())
    orders = np.array([costs[leads == arm].sum(axis=0) for arm in range(arms)])
    for mode, samples in zip(modes, orders):
        print("Lead mode, total CPU/wall by mode", mode, *samples.flatten())
    if full:
        passed = wins[0, 1] >= 9 and (orders[:, 1] < orders[:, 0]).all()
        print("Elapsed wins and both lead orders passed", bool(passed))
    return totals, charged


def run(directory, args):
    if args.fields:
        data = " ".join(map(str, (*seam.FIELDS, seam.CONTROLS[1])))+"\n"
        source = Path(__file__).with_suffix(".cpp")
        lines = seam.invoke(source, directory/"fields", data, args.check)
        print("UBSan" if args.check else "Optimized", "field checks")
        assert len(lines) == 17
        for line in lines:
            print(line)
        return
    cases = list(seam.targets())
    jobs = list(seam.controls(cases, True))
    if args.full:
        indices = (args.case,) if args.case is not None else (0, 2)
        for k in indices:
            jobs.append((cases[k], seam.CONTROLS[k], seam.TARGET, args.full, int(k != 0)))
    elif not args.check:
        for reverse in (0, 1):
            jobs.append((cases[1], seam.CONTROLS[1], seam.PILOT, 0, reverse))
    payload = [" ".join(map(str, seam.FIELDS)), str(len(jobs))]
    for case, z, n, mode, reverse in jobs:
        bits = prefix(z, n == seam.TARGET) if n else "0"
        payload.append(" ".join(map(str, (*case, z, n, mode, reverse, bits))))
    print("Experiment", "terminal" if args.ends else "wider passes")
    lines = iter(seam.invoke(build_source(directory, args.ends), directory/"passes",
                             "\n".join(payload)+"\n", args.check, ["--linear"]))
    tag, ticks = next(lines).split()
    assert tag == "clock" and int(ticks) > 0
    results = []
    for job in jobs:
        case, _, n, _, _ = job
        if n:
            results.append(summarize(lines, job, int(ticks)))
        else:
            assert next(lines) == f"audit {case[2]} 1 {case[3]} 128"
    assert not list(lines)
    print("UBSan" if args.check else "Optimized", "direct and boundary checks", 128*len(cases))
    if len(results) > 1:
        measured, charged = np.sum(results, axis=0)
        report("Pooled blocks", measured)
        report("Pooled including setup, warmup and own restart", charged)
        if args.full:
            print("At least 5% on both clocks", bool((measured[1] <= .95*measured[0]).all()))
        else:
            choices = [arm for arm in range(1, 4)
                       if all((row[arm] < row[0]).all() for row, _ in results)]
            eligible = choices or [arm for arm in range(1, 4)
                                   if measured[arm, 0] <= 1.05*measured[0, 0]]
            print("Pilot passes", choices)
            print("Pilot choice", min(eligible, key=lambda arm: measured[arm, 0], default=0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ends", action="store_true", help="Test the terminal and its adjacent layers")
    group = parser.add_mutually_exclusive_group()
    parser.add_argument("--fields", action="store_true", help="Check every shape against scalar fields")
    group.add_argument("--check", action="store_true", help="Run the selected controls under UBSan")
    group.add_argument("--full", type=int, choices=(1, 2, 3), help="Compare one mode at full width")
    parser.add_argument("--case", type=int, choices=(0, 1, 2), help="Select one full-width control")
    options = parser.parse_args()
    if options.fields and (options.ends or options.full):
        parser.error("--fields already tests both experiments at all widths")
    if options.case is not None and not options.full:
        parser.error("--case requires --full")
    seam.verify_bounds()
    with TemporaryDirectory() as workspace:
        run(Path(workspace), options)
