"""Bounded, single-process Metal comparison of packed M31 squaring plans."""

import argparse
import fcntl
from pathlib import Path
from statistics import mean, median
import subprocess
import tempfile
from time import monotonic

from mersenne_guarded_replay import ARCHIVE, EXPONENT, check_host, run_worker


ROOT = Path(__file__).resolve().parent
PLANS = [(5, 512), (11, 512), (5, 1024), (11, 1024)]


def summarize(log, paired):
    timings = {plan: {} for plan in PLANS}
    profiles = {plan: [] for plan in PLANS}
    controls = set()
    total_gpu = 0
    for line in log.splitlines():
        row = line.split()
        if row[0] == "PASS":
            controls.add((int(row[1]), int(row[2]), row[3]))
            total_gpu += float(row[5].split("=")[1])
        elif row[0] in ("WARM", "TIME", "PROFILE"):
            trial, radix, width = map(int, row[1:4])
            sample = list(map(float, row[4:]))
            if row[0] == "PROFILE":
                profiles[radix, width].append(sample)
                total_gpu += sum(sample)
            else:
                total_gpu += sample[0]
                if row[0] == "TIME":
                    timings[radix, width][trial] = sample
    if controls != {(r, w, case) for r, w in PLANS for case in ("self", "dense")}:
        raise RuntimeError("Missing full-width validation")
    print(f"Summed GPU time across validation, warmups and measurements {total_gpu:.3f} ms")
    trials = range(2, 26 if paired else 10)
    for plan in PLANS:
        samples = timings[plan]
        if set(samples) != set(trials) or len(profiles[plan]) != 4:
            raise RuntimeError("Incomplete measurements")
        gpu, wall = zip(*samples.values(), strict=True)
        phases = [median(stage) for stage in zip(*profiles[plan], strict=True)]
        print(plan, f"mean GPU/wall ms {mean(gpu):.3f}/{mean(wall):.3f}",
              f"median GPU ms {median(gpu):.3f} [{min(gpu):.3f}, {max(gpu):.3f}]",
              f"median wall ms {median(wall):.3f} phase medians", *(round(ms, 3) for ms in phases))
    block = 2 if paired else 1

    def costs(samples, column):
        return [sum(samples[i+j][column] for j in range(block)) for i in trials[::block]]

    # The final comparison uses the two widths selected in the paired run.
    for width, baseline in ((512, 512), (1024, 1024), (1024, 512)):
        for column, label in enumerate(("GPU", "wall")):
            new = costs(timings[5, width], column)
            old = costs(timings[11, baseline], column)
            savings = [100*(1-x/y) for x, y in zip(new, old, strict=True)]
            print(width, baseline, label, "paired savings %", *(round(s, 2) for s in savings),
                  f"median {median(savings):.2f} pooled {100*(1-sum(new)/sum(old)):.2f}")


def measure(source, options, link=()):
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        check_host()
        with tempfile.TemporaryDirectory() as tmp:
            binary = Path(tmp) / "measure"
            start = monotonic()
            subprocess.run(["clang++", "-std=c++20", "-O3", "-fobjc-arc", "-Wall", "-Wextra",
                            "-Werror", ROOT / source, "-framework", "Metal",
                            "-framework", "Foundation", *link, "-o", binary],
                           cwd=tmp, check=True, timeout=35)
            print(f"Host build {monotonic()-start:.2f} s", flush=True)
            check_host()
            return run_worker([binary, ROOT, *options], tmp, limit=48)


def main():
    parser = argparse.ArgumentParser()
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--paired", action="store_true", help="pace between mirrored blocks")
    modes.add_argument("--replicate", action="store_true", help="new seed and reversed block order")
    args = parser.parse_args()
    options = [f"--{key}" for key, enabled in vars(args).items() if enabled]
    log = measure("mersenne_radix_bench.mm", options)
    print(log, end="")
    summarize(log, args.paired or args.replicate)


if __name__ == "__main__":
    main()
