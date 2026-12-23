"""Measure full GPU Mersenne squares with two channels and independent GMP controls."""

import argparse
from collections import Counter, defaultdict
from statistics import mean

from mersenne_radix_bench import measure


def summarize(log, reduced):
    matches = Counter()
    samples = defaultdict(list)
    profiles = defaultdict(list)
    gpu_time = 0
    blocks = 2 if reduced else 6
    for line in log.splitlines():
        row = line.split()
        if row[0] == "MATCH":
            matches[int(row[1]), row[2]] += 1
        if row[0] != "SAMPLE":
            continue
        name = row[1]
        trial, radix, _, phase = map(int, row[2:6])
        gpu, wall = map(float, row[6:8])
        gpu_time += gpu
        if name == "timed":
            samples[trial, radix].append((gpu, wall))
        if name == "profile":
            profiles[radix, phase].append(gpu)
    print(f"Total GPU timestamps {gpu_time:.3f} ms")
    if matches[5, "rejected_minus_2Q"] != 1:
        raise ValueError("missing silent alias check")
    for radix in (5, 11):
        for name in ("first", "second", "restart", "profile"):
            expected = 2 if name == "profile" and not reduced else 1
            if matches[radix, name] != expected:
                raise ValueError("incomplete integer comparisons")
        phases = [mean(profiles[radix, i]) for i in range(4)]
        print(radix, "weight / 31 / 61 / carry (ms)", *(round(v, 3) for v in phases))
    for column, label in enumerate(("GPU", "wall")):
        times = {5: [], 11: []}
        for i in range(blocks):
            for radix in (5, 11):
                pair = samples[i, radix]
                if len(pair) != 2:
                    raise ValueError("missing mirrored sample")
                times[radix].append(mean(t[column] for t in pair))
        new, old = times[5], times[11]
        savings = [100*(1-x/y) for x, y in zip(new, old, strict=True)]
        print(label, "paired saving %", *(round(s, 2) for s in savings))
        print(label, f"10M {mean(new):.4f} ms 11M {mean(old):.4f} ms",
              f"pooled {100*(1-sum(new)/sum(old)):.3f}% speedup {sum(old)/sum(new):.4f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--small", action="store_true", help="use 1/64 of the positions")
    parser.add_argument("--repeat", action="store_true", help="change input seed and reverse order")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--swap", action="store_true", help="use alternate widths for both plans")
    layout.add_argument("--same", action="store_true", help="use width 512 for both plans")
    args = parser.parse_args()
    options = [f"--{key}" for key, enabled in vars(args).items() if enabled]
    log = measure("mersenne_radix_square.mm", options,
                  ["-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-lgmp"])
    print(log, end="")
    summarize(log, args.small)


if __name__ == "__main__":
    main()
