"""Run or replay paired Apple GPU measurements of the reciprocal reduction."""

import argparse
from math import isfinite
from pathlib import Path
from statistics import mean

from mersenne_radix_bench import measure


PLANS = [(58, 0), (58, 1), (10, 0), (10, 1)]
M = 4_613_789


def summarize(log):
    controls = set()
    checks = {}
    endpoint = None
    samples = {plan: [] for plan in PLANS}
    trial_order = {r: [] for r in range(-2, 8)}
    total = 0.0
    for line in log.splitlines():
        tag, *fields = line.split()
        if tag in ("DEVICE", "INPUT", "ALLOCATED"):
            print(line)
        elif tag == "ENDPOINT":
            endpoint = tuple(map(int, fields))
        elif tag == "PASS":
            m, count, factor, shift, local, answer = map(int, fields[:6])
            condition = m, count, factor, shift
            assert 0 <= answer < 6 and checks.setdefault(condition, answer) == answer
            assert (*condition, local) not in controls
            controls.add((*condition, local))
            total += float(fields[6])
        elif tag in ("WARM", "TIME"):
            trial, count, local = map(int, fields[:3])
            gpu, wall = map(float, fields[3:])
            assert all(isfinite(x) and x > 0 for x in (gpu, wall))
            assert (trial < 0) == (tag == "WARM")
            trial_order[trial].append((count, local))
            total += gpu
            if trial >= 0:
                times = samples[count, local]
                assert len(times) == trial
                times.append((gpu, wall))
    expected = {(m, 58 if s % 2 else 10, (1, 3, 6)[s % 3], s, local)
                for m in (121, 254, 513) for s in range(6) for local in (0, 1)}
    expected.update((M, count, f, s, local) for count, local in PLANS for f, s in ((6, 3), (1, 0)))
    assert expected == controls
    if endpoint is not None:
        assert endpoint == trial_order[7][-1]
    assert all(sorted(order) == sorted(PLANS) for order in trial_order.values())
    for first in (0, 4):
        for plan in PLANS:
            assert sorted(trial_order[r].index(plan) for r in range(first, first+4)) == list(range(4))
    print("checked reductions", len(controls), "total GPU ms", round(total, 3))
    for plan, timings in samples.items():
        gpu, wall = zip(*timings, strict=True)
        print(plan, "mean GPU/wall ms", round(mean(gpu), 6), round(mean(wall), 6))
    for old, new in (((58, 0), (58, 1)), ((10, 0), (10, 1)),
                     ((58, 0), (10, 0)), ((58, 1), (10, 1))):
        for column, label in enumerate(("gpu", "wall")):
            before = [x[column] for x in samples[old]]
            after = [x[column] for x in samples[new]]
            savings = [100*(1-sum(after[part])/sum(before[part]))
                       for part in (slice(None), slice(4), slice(4, None))]
            wins = sum(a < b for a, b in zip(after, before, strict=True))
            print(old, "to", new, label, "wins", wins, "savings % all/first/last",
                  *(round(x, 4) for x in savings))
    return samples, trial_order, endpoint


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--log", type=Path, help="Read a previously measured raw log")
    parser.add_argument("--save", type=Path, help="Write a fresh log")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--replicate", action="store_true")
    mode.add_argument("--reverse", action="store_true")
    args = parser.parse_args()
    if args.log:
        if args.save or args.replicate or args.reverse:
            parser.error("replay accepts only --log")
        report = args.log.read_text()
    else:
        options = [f"--{key}" for key in ("replicate", "reverse") if getattr(args, key)]
        report = measure("prime_norm_window_reciprocal_metal.mm", options, ("-Wno-unused-function",))
        if args.save:
            with args.save.open("x") as stream:
                stream.write(report)
    _, _, last = summarize(report)
    if not args.log and last is None:
        raise RuntimeError("final timed output was not checked")
