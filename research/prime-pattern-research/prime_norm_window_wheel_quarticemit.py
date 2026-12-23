"""Validate the paired carry and next-digit trial against independent GMP outputs."""

from argparse import ArgumentParser
from math import isfinite
from pathlib import Path
from statistics import mean
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticdevice as gpu
import prime_norm_window_wheel_quarticinner as inner
import prime_norm_window_wheel_quarticlimb as limb


ARMS = ("limb", "emit")
TURN_ARMS = ("emit", "turn")
SHUFFLE_ARMS = ("turn", "shuffle")
SIXTEEN_ARMS = ("turn", "sixteen")
TRIPLE_ARMS = ("turn", "triple")
BRIDGE_ARMS = ("turn", "bridge")
SINGLE_ARMS = ("bridge", "single")
FOLD_ARMS = ("single", "fold")
RESOURCES = (*limb.RESOURCES, ("emit", 256), ("head", 256), ("finish", 256))
TURN_RESOURCES = (*RESOURCES, ("turn_forward", 128), ("turn_inverse", 128), ("turn_two", 128))
SHUFFLE_RESOURCES = (*TURN_RESOURCES, ("shuffle_two", 128))
SIXTEEN_RESOURCES = (*TURN_RESOURCES, ("sixteen_two", 128))
TRIPLE_RESOURCES = (*TURN_RESOURCES, ("triple_forward", 128), ("triple_inverse", 128), ("triple_two", 128))
BRIDGE_RESOURCES = (*TURN_RESOURCES, ("bridge_forward", 128), ("bridge_inverse", 128))
SINGLE_RESOURCES = (*BRIDGE_RESOURCES, ("single_forward", 128), ("single_inverse", 128),
                    ("single_two", 128), ("single_project", 256), ("single_interpolate", 256))
FOLD_RESOURCES = (*SINGLE_RESOURCES, ("fold_forward", 128), ("fold_inverse", 128), ("fold_two", 128))
KERNELS = {
    ARMS: RESOURCES,
    TURN_ARMS: TURN_RESOURCES,
    SHUFFLE_ARMS: SHUFFLE_RESOURCES,
    SIXTEEN_ARMS: SIXTEEN_RESOURCES,
    TRIPLE_ARMS: TRIPLE_RESOURCES,
    BRIDGE_ARMS: BRIDGE_RESOURCES,
    SINGLE_ARMS: SINGLE_RESOURCES,
    FOLD_ARMS: FOLD_RESOURCES,
}
ORDERS = [(0, 1), (1, 0), (1, 0), (0, 1)]*4
REPLAY_ORDER = (0, 1, 1, 0)*2


def arms(turn=False, shuffle=False, sixteen=False, triple=False, bridge=False, single=False, fold=False):
    variants = ((shuffle, SHUFFLE_ARMS), (sixteen, SIXTEEN_ARMS),
                (triple, TRIPLE_ARMS), (bridge, BRIDGE_ARMS), (single, SINGLE_ARMS),
                (fold, FOLD_ARMS))
    selected = [labels for active, labels in variants if active]
    gpu.check(len(selected) <= 1, "choose one paired kernel comparison")
    if selected:
        return selected[0]
    return TURN_ARMS if turn else ARMS


def params(chain=False, turn=False, shuffle=False, sixteen=False, triple=False,
           bridge=False, single=False, fold=False):
    return limb.params(chain=chain)


def expected(chain=False, turn=False, shuffle=False, sixteen=False, triple=False,
             bridge=False, single=False, fold=False):
    hashes = limb.CHAIN_HASHES if chain else inner.HASHES
    labels = arms(turn, shuffle, sixteen, triple, bridge, single, fold)
    return {f"{arm}{step}": digest for arm in labels for step, digest in hashes.items()}


def replay_overhead(rows):
    """Pair consecutive two-step control visits, alternating which visit forces a replay."""
    gpu.check(len(rows) == len(REPLAY_ORDER), "missing replay timings")
    times = []
    for index, (line, forced) in enumerate(zip(rows, REPLAY_ORDER, strict=True)):
        fields = line.split()
        gpu.check(len(fields) == 4 and fields[:3] == ["REPLAY", str(index), str(forced)],
                  "unexpected replay order")
        ms = float(fields[3])
        gpu.check(isfinite(ms) and ms > 0, "invalid replay timing")
        times.append(ms)
    return mean(times[i+1]-times[i] if REPLAY_ORDER[i] == 0 else times[i]-times[i+1]
                for i in range(0, len(times), 2))


def validate(log, chain=False, turn=False, shuffle=False, sixteen=False, triple=False,
             bridge=False, single=False, fold=False):
    labels = arms(turn, shuffle, sixteen, triple, bridge, single, fold)
    steps = (inner.CHAIN_CHECKPOINTS if chain else inner.CHECKPOINTS)[-1]
    records = log.splitlines()
    gpu.check(len(records) >= 2 and records[-1] == "DONE", "incomplete carry log")
    report = records.pop(-2).split()
    gpu.check(len(report) == 5 and report[:2] == ["RECOVERY", "1"], "missing forced replay")
    total, low, high = map(int, report[2:])
    gpu.check(0 <= low == high < steps and total == len(ORDERS)*low, "invalid recovery count")
    print("Forced recoveries and timed recoveries", 1, total)
    if labels != ARMS:
        start = -len(REPLAY_ORDER)-1
        overhead = replay_overhead(records[start:-1])
        del records[start:-1]
    lines = iter(records)
    inner.validate_setup(lines, gpu.A if chain else inner.A, KERNELS[labels])
    visits = inner.validate_timing(lines, labels, ORDERS, steps=steps)
    if labels != ARMS:
        print("Observed paired mean forced minus unforced replay ms", round(overhead, 9))
    return visits


def replay(chain, turn=False, shuffle=False, sixteen=False, triple=False,
           bridge=False, single=False, fold=False):
    from prime_norm_window_wheel_quartict4 import package, PREFIX, Trial

    trial = Trial(emit=True, chain=chain, turn=turn, shuffle=shuffle,
                  sixteen=sixteen, triple=triple, bridge=bridge, single=single, fold=fold)
    sources, hashes, _ = package(**trial.flags)
    flags = [arg for arg in trial.build if arg.startswith("-DQUARTIC_")]
    with TemporaryDirectory(prefix="quartic-emit-") as tmp:
        folder = Path(tmp)
        for name, body in sources.items():
            (folder/name).write_text(body)
        program = folder/"replay"
        run(["clang++", "-x", "c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-DQUARTIC_HOST_TEST", *flags, "-I", Path(__file__).parent,
             folder/(PREFIX+"emit.cu"), "-o", program], check=True)
        with Popen([program], stdout=PIPE) as child:
            digest = inner.digit_digest(child.stdout, "common first square")
            gpu.check(not child.stdout.read(1) and child.wait() == 0, "host replay failed")
            gpu.check(all(digest == hashes[arm+"1"] for arm in trial.arms),
                      "common host square mismatch")
        print("Common host square matched GMP")


if __name__ == "__main__":
    from prime_norm_window_wheel_quartict4 import TURN_VARIANTS

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--chain", action="store_true", help="use the longer mixed-scale fixture")
    parser.add_argument("--turn", action="store_true", help="check the quarter-turn pair")
    kernel = parser.add_mutually_exclusive_group()
    for name, description in TURN_VARIANTS.items():
        kernel.add_argument("--"+name, action="store_true", help=f"compare {description}")
    replay(**vars(parser.parse_args()))
