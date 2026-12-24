"""Verify connected degree-eight squares against dense known fractions."""

import argparse
from itertools import product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_family_four_sign_host as host
from gfn_family_four_sign_recount import direct_norm


def choose(secondary):
    """First eligible 38-bit survivor at the selected weight and orientation."""
    assert fmpz(1_000_003).is_prime()
    qs = [q for q in range(2**25+1, 2**38, 2**25) if fmpz(q).is_prime()]
    assert len(qs) == 628
    for x, y, k, both in host.LABELS:
        if k != (1 if secondary else 2) or not both:
            continue
        for side, sign in enumerate((1, -1)):
            if secondary and sign != -1:
                continue
            if all(direct_norm(x, y, q)[side] for q in qs):
                print("Target x, y, S/W, depth", x, y, sign, 38)
                return x, sign
    raise AssertionError("No eligible geometry")


def report(samples, ticks, packed):
    print("Conversion", "packed" if packed else "GMP")
    groups = [(x, sign) for x, _, k, both in host.LABELS if k and both for sign in (1, -1)]
    sizes = (4096, 32768)
    assert set(samples) == set(product(sizes, groups, range(6), range(3)))
    print("Timing rows", len(samples))
    print("Deferred / immediate, deferred / plain on CPU then wall")
    for n in sizes:
        for subset in [[case] for case in groups]+[groups]:
            trials = list(product(subset, range(6)))
            sums = [[sum(samples[n, case, t, arm][clock] for case, t in trials)
                     for arm in range(3)] for clock in range(2)]
            ratios = [ratio for p, i, d in sums for ratio in (d/i, d/p)]
            print(n, subset[0] if len(subset) == 1 else "pooled", *(f"{r:.7f}" for r in ratios))
            if len(subset) == 1:
                continue
            print("CPU seconds plain, immediate, deferred", *(f"{v/ticks:.6f}" for v in sums[0]))
            for clock, name in enumerate(("CPU", "wall")):
                wins = sum(samples[n, case, t, 2][clock] < samples[n, case, t, 1][clock]
                           for case, t in trials)
                print(name, "wins, headroom under proxy %", wins,
                      f"{100*(1_540_626/1_522_712-ratios[2*clock+1]):.6f}")


def compare(samples, physical, ticks, options):
    print("Packed / GMP on matched jobs, CPU then wall")
    regular, packed = samples
    assert regular.keys() == packed.keys()
    for size in (() if options.second else (4096, 32768)):
        for arm in range(3):
            keys = [key for key in regular if key[0] == size and key[-1] == arm]
            ratios = []
            wins = []
            for clock in range(2):
                base, adjusted = (sum(source[key][clock] for key in keys) for source in samples)
                ratios.append(adjusted/base)
                wins.append(sum(packed[key][clock] < regular[key][clock] for key in keys))
            print("Step", size, arm, *(f"{r:.7f}" for r in ratios), "wins", *wins)
    order = [1, 0, 0, 1] if options.reverse else [0, 1, 1, 0]
    assert [row[0] for row in physical] == order
    for clock, scale in ((1, ticks), (2, 10**9)):
        total = [sum(row[clock] for row in physical if row[0] == path) for path in (0, 1)]
        print("Target", "CPU" if clock == 1 else "wall", "GMP, packed, ratio, speedup",
              *(f"{v/scale:.7f}" for v in total), f"{total[1]/total[0]:.7f}", f"{total[0]/total[1]:.7f}")


def run(binary, target, data, check, options):
    boundary, header, *rows = host.invoke(Path(__file__).with_suffix(".cpp"), binary, data, check)
    print(boundary)
    name, tests, ticks = header.split()
    assert name == "short" and tests == "48"
    print("UBSan" if check else "Optimized", "short walks", 6*int(tests))
    if check:
        assert not rows
        return
    samples = [{}, {}]
    physical = []
    verified = 0
    peak = None
    for row in rows:
        name, *parts = row.split()
        values = list(map(int, parts))
        if name == "sample":
            n, x, sign, trial, arm, path, cpu, wall = values
            key = n, (x, sign), trial, arm
            assert min(cpu, wall) > 0 and key not in samples[path]
            samples[path][key] = cpu, wall
        elif name == "setup":
            print("Shared setup CPU, wall seconds", values[0]/int(ticks), values[1]/1e9)
        elif name == "target":
            trial, path, cpu, wall = values
            assert trial == len(physical) and min(cpu, wall) > 0
            physical.append((path, cpu, wall))
            print("Target path, CPU, wall seconds", path, cpu/int(ticks), wall/1e9)
        elif name == "verified":
            n, x, sign, k, bit, p, d = values
            verified += 1
            assert n == 2**21 and (x, sign) == target and k == (1 if options.second else 2)
            step = (verified-1) % 2+1
            assert bit == 2-step and p == 3**step and d == 1_000_003**(2**step)
            if verified <= 2:
                print(row)
        else:
            assert name == "peak" and peak is None
            peak, modulus = values
            assert modulus == prod(host.FIELDS) and 0 < 1000*peak < 995*modulus
            print("Maximum recovered magnitude / Q", f"{peak/modulus:.10f}")
    assert verified == 8 and peak is not None
    if not options.second:
        for path in (0, 1):
            report(samples[path], int(ticks), path)
    compare(samples, physical, int(ticks), options)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--reverse", action="store_true", help="Run packed conversion first at target size")
    parser.add_argument("--second", action="store_true", help="Use the k=1 confirmation and skip reduced timing")
    args = parser.parse_args()
    fields, labels = host.inputs().split("\n", 1)
    target = choose(args.second)
    data = f"{fields}\n{target[0]} {target[1]} {int(args.reverse)} {int(args.second)}\n{labels}"
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"walk"
        run(binary, target, data, True, args)
        if not args.check_only:
            run(binary, target, data, False, args)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable all arithmetic checks")
    main()
