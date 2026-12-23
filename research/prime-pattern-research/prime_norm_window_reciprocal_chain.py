"""Measure checked consecutive reciprocal squares and read the saved endpoint logs."""

import argparse
from math import isfinite
from pathlib import Path
from statistics import mean

from mersenne_radix_bench import measure
from prime_norm_window_reciprocal_metal import M


def compare(label, baseline, candidate):
    for index, metric in enumerate(("GPU", "wall")):
        old, new = [[sample[index] for sample in series] for series in (baseline, candidate)]
        wins = sum(x > y for x, y in zip(old, new, strict=True))
        savings = [100*(1-sum(new[subset])/sum(old[subset]))
                   for subset in (slice(None), slice(4), slice(4, None))]
        print(metric, "ms/square", label, round(mean(old), 6), round(mean(new), 6),
              "wins", wins, "savings % all/first/last", *(round(s, 4) for s in savings))


def summarize_widths(log, small=False, replicate=None, shared_entry=False, aligned=False, handoff=False):
    """Require both arithmetic controls and checked reference chains in launch order."""
    if sum((shared_entry, aligned, handoff)) > 1:
        raise ValueError("choose one paired comparison")
    unit = aligned or handoff
    rows = iter(log.splitlines())

    def record(tag, *expected):
        parts = next(rows, "").split()
        prefix = [tag, *map(str, expected)]
        if parts[:len(prefix)] != prefix:
            raise ValueError(f"expected {prefix}, found {parts}")
        return parts[len(prefix):]

    def timing(value):
        ms = float(value)
        if not isfinite(ms) or ms <= 0:
            raise ValueError("missing paired timestamp")
        return ms

    seed_text, = record("CHAIN_SEED")
    seed = int(seed_text)
    reverse = seed == 207800361
    if seed not in (360002079, 207800361) or (replicate is not None and reverse != replicate):
        raise ValueError("unexpected paired seed")
    compact = (3942645761, 4076863489, 4194304001)
    fields = compact if shared_entry or unit else (2113929217, 2095054849, 4076863489)+compact
    for p in fields:
        shared, = record("SETUP", "scalar", p)
        print("scalar", p, shared)
    streams = ("staged",) if unit else (16,) if shared_entry else (18, 16)
    for width in streams:
        shared, = record("SETUP", "stream", width)
        print("stream", width, shared)
    if unit:
        shared, = record("SETUP", "shared", "column", 64)
        print("aligned entry and column", shared)
        if handoff:
            shared, = record("SETUP", "handoff", 64, 32, 14_548_992)
            lead, follow = shared.removeprefix("shared=").split("/")
            if not shared.startswith("shared=") or min(int(lead), int(follow)) <= 0:
                raise ValueError("invalid handoff shared memory")
            print("handoff lead and follow", shared)
            plans = ("column", "handoff")
        else:
            plans = ("staged", "column")
        labels = ",".join(plans)
    elif shared_entry:
        shared, = record("SETUP", "shared", "16S")
        print("shared entry", shared)
        plans = (16, "16S")
        labels = "separate,shared"
    else:
        plans = (18, 16)
        labels = "18M,16M"
    total = 0
    coefficients = 0
    for width in plans:
        if unit:
            for sign in (-1, 1):
                gpu, = record("TERMINAL", width, sign, 8_306_688)
                total += timing(gpu)
                coefficients += 8_306_688
            continue
        length = 4*(M if width == 18 else 4_152_410)+1
        for alternating in (0, 1):
            gpu, = record("LIFT", width, alternating, length)
            total += timing(gpu)
            coefficients += length
    memory, = record("MEMORY", "paired")
    if int(memory) <= 0:
        raise ValueError("invalid device allocation")
    order = plans[::-1] if reverse else plans
    gmp_ms = 0
    for width in order:
        gpu, wall = record("ORACLE", width, 6 if small else 1, 2)
        total += timing(gpu)
        gmp_ms += timing(wall)
    trials = {plan: [] for plan in plans}
    if not small:
        for trial in range(8):
            for width in (order[::-1] if trial % 2 else order):
                gpu, wall = map(timing, record("WIDTH", trial, width, 2))
                total += gpu
                trials[width].append((gpu/2, wall/2))
    if next(rows, None) is not None:
        raise ValueError("unexpected records following paired run")
    label = "verified terminal digits" if unit else "verified coefficient slots"
    print("seed", seed, label, coefficients, "device bytes after controls", memory,
          "GPU ms", round(total, 3), "GMP checks ms", round(gmp_ms, 3))
    if not small:
        compare(labels, trials[plans[0]], trials[plans[1]])
    return trials


def summarize(log, small=False, scalar=False, stream=False, prune=None):
    if not __debug__:
        raise RuntimeError("Endpoint replay requires assertions")
    inputs = set()
    raw_checks = []
    stream_checks = []
    paired = stream or bool(prune)
    scalar = scalar or paired
    variant = None
    answers = {}
    order = []
    trials = {58: [], 10: []}
    streamed = {58: [], 10: []}
    total = gmp_ms = 0
    seed = None
    for line in log.splitlines():
        tag, *parts = line.split()
        if tag in ("MEMORY", "SETUP"):
            print(line)
        elif tag == "PRUNE":
            assert variant is None and parts in (["phase"], ["octet"])
            variant = parts[0]
        elif tag == "CHAIN_SEED":
            assert seed is None
            seed = int(parts[0])
            assert seed in (360002079, 207800361)
        elif tag == "RAW":
            alternating, length, elapsed = parts
            gpu = float(elapsed)
            assert scalar and int(length) == 4*M+1 and isfinite(gpu) and gpu > 0
            raw_checks.append(int(alternating))
            total += gpu
        elif tag == "STREAM":
            count, factor, length, elapsed = parts
            gpu = float(elapsed)
            assert paired and int(length) == 2*M and isfinite(gpu) and gpu > 0
            stream_checks.append((int(count), int(factor)))
            assert len(stream_checks) == len(raw_checks)
            total += gpu
        elif tag == "GMP":
            m, count, factor, shift, steps, answer = map(int, parts[:6])
            case = m, count, factor, shift, steps
            assert case not in inputs and 0 <= answer < 6
            if scalar:
                assert shift == answer == 0 and raw_checks == [0, 1]
            inputs.add(case)
            gpu, cpu = map(float, parts[6:])
            assert all(isfinite(x) and x > 0 for x in (gpu, cpu))
            total += gpu
            gmp_ms += cpu
            if m == M:
                answers[count] = answer
        elif tag in ("CHAIN", "FLOW"):
            assert tag == "CHAIN" or paired
            samples = trials if tag == "CHAIN" else streamed
            trial, count, steps, shift = map(int, parts[:4])
            gpu, wall = map(float, parts[4:])
            assert all(isfinite(x) and x > 0 for x in (gpu, wall))
            assert trial == len(samples[count]) and steps == 2 and shift == answers[count]
            order.append((tag, count))
            samples[count].append((gpu/steps, wall/steps))
            total += gpu
        else:
            raise ValueError(f"unknown record {tag}")
    expected = set()
    if scalar:
        assert raw_checks == [0, 1]
        print("Verified full-width raw coefficients", len(raw_checks)*(4*M+1))
        if paired:
            assert stream_checks == [(58, 3), (10, 6)]
            print("Matched streamed digits", len(stream_checks)*2*M)
    else:
        expected = {(4501, count, (1, 3, 6)[s % 3], s, 3) for count in trials for s in range(6)}
    if not small:
        expected.update((M, count, 1, 0, 2) for count in trials)
    assert seed and inputs == expected and variant == prune
    print("seed", seed, "reference chains", len(inputs), "GPU ms", round(total, 3),
          "GMP check elapsed ms", round(gmp_ms, 3))
    if small:
        assert not order
        return
    plans = [("CHAIN", 58), ("CHAIN", 10)]
    sequence = [(0, 1), (1, 0)]
    if paired:
        plans.extend([("FLOW", 58), ("FLOW", 10)])
        sequence = [(0, 1, 3, 2), (1, 2, 0, 3), (2, 3, 1, 0), (3, 0, 2, 1)]
    stride = -1 if seed == 207800361 else 1
    assert order == [plans[i] for row in sequence for i in row[::stride]]*(8//len(sequence))
    compare("58,10", trials[58], trials[10])
    if paired:
        labels = f"original,{prune}" if prune else "staged,stream"
        compare(f"{prune or 'stream'} 58,10", streamed[58], streamed[10])
        for count in trials:
            compare(f"{labels} {count}", trials[count], streamed[count])
        compare(f"{labels} 58,10", trials[58], streamed[10])
    return trials


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--log", type=Path, help="Replay a measured report")
    parser.add_argument("--save", type=Path, help="Save a fresh report")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--scalar", action="store_true", help="Use three 32-bit residue transforms")
    layout.add_argument("--stream", action="store_true", help="Pair staged and streamed scalar recovery")
    layout.add_argument("--sixteen", action="store_true", help="Compare matched 18M and 16M complete squares")
    layout.add_argument("--shared", action="store_true", help="Compare separate and shared 16M input reads")
    layout.add_argument("--aligned", action="store_true", help="Compare staged and fused aligned 16M inverses")
    layout.add_argument("--handoff", action="store_true", help="Compare single and paired 64-column strips")
    layout.add_argument("--prune", choices=("phase", "octet"),
                        help="Pair original and optimized transforms with streamed recovery")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true",
                      help="Only run arithmetic checks, including GMP endpoints for 16M comparisons")
    mode.add_argument("--replicate", action="store_true", help="New seed and reversed launch order")
    args = parser.parse_args()
    if args.log:
        if args.save or args.replicate:
            parser.error("log replay requires a single input")
        report = args.log.read_text()
    else:
        flags = ("scalar", "stream", "sixteen", "shared", "aligned", "handoff", "check", "replicate")
        options = [f"--{key}" for key in flags if getattr(args, key)]
        if args.prune:
            options.extend(["--prune", args.prune])
        report = measure("prime_norm_window_reciprocal_chain.mm", options,
                         ("-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-lgmp"))
        if args.save:
            with args.save.open("x") as stream:
                stream.write(report)
    if args.sixteen or args.shared or args.aligned or args.handoff:
        summarize_widths(report, args.check, None if args.log else args.replicate,
                         args.shared, args.aligned, args.handoff)
    else:
        summarize(report, args.check, args.scalar, args.stream, args.prune)
