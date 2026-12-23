"""Matched odd and even quartic fields and independent full-digit GMP checks."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from statistics import mean, median
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory
import math
import sys

import prime_norm_window_wheel_quarticdevice as gpu


A = 83_056_058
MULTIPLIERS = {"odd": -235, "even": -238}
ARMS = ("oddtrace", "eventrace", "oddfull", "evenfull")
CHECKPOINTS = (1, 2, 8)

# Joint order 27 * 2^20. Negative twists first, positive twists second.
EVEN_FIELDS = (
    (18446743964922937343, (16517653906100140928, 13945341538585752889),
     (1138171532310136976, 5162204187216199116, 13510813137958686574, 17082299072360852019)),
    (18446743490477948927, (17802324462347360167, 3545448116766508201),
     (10888981898454367635, 13877361378478989247, 14067184119582514677, 16506703074917975221)),
    (18446744007333642239, (11360471948397516411, 4244650636184435126),
     (995047296058720870, 1231899348520398803, 5075167471738318221, 11144629891016204344)),
    (18446743940688248831, (9788797130007938235, 18171833877137417261),
     (4064412098116298617, 8160275375693780298, 12025017640250901980, 12643782767315516766)),
)

ODD_FIELDS = (
    (18446744056567431167, (10948412205186505545, 15520524411295425111),
     (1379724803964088180, 6826723178879005842, 12848677053616520943, 15838363076675247368)),
    (18446743873335066623, (5757213169719538445, 6459987572307394554),
     (10089908794165808235, 14630874312823489855, 15050180922762502033, 15569267590253399745)),
    (18446743903033884671, (6301561665926047234, 10187691497868084776),
     (1085308435238703873, 3255792430350616211, 6369377972729108366, 7736265064715456220)),
    (18446743901221945343, (4843282370733099681, 15999423493996549761),
     (3404710046339088073, 4212721394546876468, 11336661841283377426, 17939394520274548718)),
)

FIELDS = {"odd": ODD_FIELDS, "even": EVEN_FIELDS}
HASHES = {
    "odd": {
        1: "d8fe35d77edc2ddbda188e5a952a8484b83a15e385c3b2f0efec8a4d7b9acf08",
        2: "3d0173c4e1c2da60c06bd9da34736de9a0a199f1c5c5761c21fa4570679e2656",
        8: "17f155808940ee63654a2ffae2b0d40a9fbb222a017878d4df2ffb2d01e34179",
    },
    "even": {
        1: "2e26e5c11ba06b945bd2ca5f8da5d698ab64ff1cca328babd69d0b18f9b9b8b9",
        2: "0f4d25eb7db481536e461946ff587d9fb18a614c3ebf5f9abd05b7f9feafa28b",
        8: "10b41b1f0f6db7083eba4bc4b4e12948d6c2186644d1f5552c958bb0b8e8970d",
    },
}


def params(parity):
    v = MULTIPLIERS[parity]
    return "\n".join(gpu.field(i, *row, t=1, v=v, exponent=A)
                     for i, row in enumerate(FIELDS[parity]))


def expected():
    digests = {}
    for arm in ARMS:
        parity = "odd" if arm.startswith("odd") else "even"
        for step in CHECKPOINTS:
            digests[f"{arm}{step}"] = HASHES[parity][step]
    return digests


def reference(parity):
    """Hash each complete balanced digit array followed by its signed top trit."""
    gpu.check(sys.byteorder == "little", "reference requires little-endian integers")
    source = Path(__file__).with_name("prime_norm_window_wheel_quarticdeviceref.cpp")
    gmp = Path("/opt/homebrew/opt/gmp")
    with TemporaryDirectory(prefix="quartic-pair-") as tmp:
        program = Path(tmp)/"oracle"
        run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
             f"-DQUARTIC_PAIR_V={MULTIPLIERS[parity]}", "-I", gmp/"include", source,
             "-L", gmp/"lib", "-lgmp", "-o", program], check=True)
        hashes = {}
        with Popen([program], stdout=PIPE) as child:
            for step in CHECKPOINTS:
                digest = sha256()
                remaining = 4*gpu.N*8+4
                while remaining:
                    data = child.stdout.read(min(remaining, 1 << 20))
                    gpu.check(data, f"short {parity} reference at step {step}")
                    digest.update(data)
                    remaining -= len(data)
                hashes[step] = digest.hexdigest()
            gpu.check(not child.stdout.read(1) and child.wait() == 0, "reference failed")
    return hashes


def host_check(parity):
    """Replay all four row transforms, the parallel carry and a GMP square."""
    gmp = Path("/opt/homebrew/opt/gmp")
    with TemporaryDirectory(prefix="quartic-paired-host-") as tmp:
        folder = Path(tmp)
        name = "prime_norm_window_wheel_quartic"
        (folder/f"{name}{parity}params.hpp").write_text(params(parity))
        source = folder/"host.cpp"
        source.write_text(f'#include "{name}pair.cuh"\n')
        program = folder/"host"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-DQUARTIC_HOST_TEST", "-DQUARTIC_OUTER", f"-DQUARTIC_{parity.upper()}",
             "-I", folder, "-I", Path(__file__).parent, "-I", gmp/"include", source,
             "-L", gmp/"lib", "-lgmp", "-o", program], check=True)
        log = run([program], check=True, text=True, stdout=PIPE).stdout
        gpu.check(log.splitlines() == [f"PASS {arm} {A} 1 {MULTIPLIERS[parity]} 0"
                                       for arm in range(4)], "unexpected host replay")
        print(parity, "four host paths, warp carry and exact square passed")


def contrast(rows, left, right):
    """Positive deltas mean the second arm was slower, in microseconds."""
    half = len(rows)//2
    first = [row for row in rows if list(row).index(left) < list(row).index(right)]
    last = [row for row in rows if list(row).index(left) > list(row).index(right)]
    gpu.check(len(first) == len(last) == half, "lead order imbalance")

    def differences(group):
        return [1000*(row[right]-row[left]) for row in group]

    deltas = differences(rows)
    parts = [mean(deltas), median(deltas)]
    parts.extend(mean(differences(group)) for group in (rows[:half], rows[half:], first, last))
    print(ARMS[right], "minus", ARMS[left], "us, mean, median, halves, first leads, second leads",
          *(round(d, 5) for d in parts), "second faster", sum(d < 0 for d in deltas),
          "of", len(rows), "consistent direction", min(parts) > 0 or max(parts) < 0)
    if (left, right) == (0, 1):
        print("All six trace comparisons inside pilot margin", max(parts) < 124.6398)


def validate(log):
    lines = iter(log.splitlines())
    for multiplier in MULTIPLIERS.values():
        gpu.check(next(lines) == f"DEVICE Tesla T4 7 5 {A} {4*gpu.N} {multiplier}", "paired device")
        for label in ("trace_project", "trace_interpolate", "full_project", "full_interpolate", "lift"):
            fields = next(lines).split()
            gpu.check(fields[:2] == ["RESOURCE", label], "kernel order")
            regs, local, shared, threads = map(int, fields[2:])
            gpu.check(regs > 0 and min(local, shared) >= 0 and threads >= (256 if label == "lift" else 192),
                      "paired resource limit")
        for label in ("SETUP", "CHECKS"):
            tag, seconds = next(lines).split()
            gpu.check(label == tag and 0 < float(seconds) < 100, "invalid paired setup or checks")

    # Explicit counterbalanced orders, separate from the driver's arithmetic.
    orders = [(0, 1, 3, 2), (1, 2, 0, 3), (2, 3, 1, 0), (3, 0, 2, 1)]
    orders = (orders+[order[::-1] for order in orders])*4
    clocks = [[] for _ in ARMS]
    memory = set()
    rows = []
    for i, order in enumerate(orders):
        row = {}
        for arm in order:
            fields = next(lines).split()
            gpu.check(fields[:4] == ["TIME", str(i), str(arm), "8"], "paired visit order")
            ms = float(fields[4])
            before, after, mem = map(int, fields[5:])
            gpu.check(math.isfinite(ms) and ms > 0 and min(before, after, mem) > 0, "bad timing")
            row[arm] = ms/8
            clocks[arm].extend((before, after))
            memory.add(mem)
        rows.append(row)
    gpu.check(list(lines) == ["DONE"], "incomplete paired run")
    print("Memory MHz", sorted(memory))
    for i, name in enumerate(ARMS):
        values = [row[i] for row in rows]
        print(name, "mean and median ms", round(mean(values), 8), round(median(values), 8),
              "SM MHz mean and range", round(mean(clocks[i]), 2), min(clocks[i]), max(clocks[i]))
    for left, right in ((0, 1), (2, 3), (2, 0), (3, 1)):
        contrast(rows, left, right)
    return rows


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--reference", action="store_true", help="regenerate and check both GMP digests")
    parser.add_argument("--host", action="store_true", help="verify both first squares on the host")
    args = parser.parse_args()
    for parity in MULTIPLIERS:
        print(parity, "parameter bytes", len(params(parity)))
        if args.host:
            host_check(parity)
        if args.reference:
            actual = reference(parity)
            print(parity, "GMP SHA256", actual)
            gpu.check(actual == HASHES[parity], f"{parity} reference hashes changed")
