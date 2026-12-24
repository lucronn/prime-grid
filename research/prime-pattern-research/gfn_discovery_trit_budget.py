"""Cost allowance from the linked binary images and the isolated cubic carry probes."""

from argparse import ArgumentParser
from fractions import Fraction
from math import log2
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import gfn_discovery_compact_price as linked
from gfn_discovery_trit_dispatch import BLOCKS, EPOCHS, FIELDS, GROUP, ROWS, TILES
from gfn_discovery_trit_native import BINARY, CASES, PROBES, TERNARY, native, profiles, stage
from gfn_discovery_trit_reset import LOG, MAX_BITS, MIN_BITS


ACTIVE = ROWS * TILES
MIDDLE = FIELDS * 4096
RESERVE_WIDTH = 16384


def allowance():
    upper = LOG + Fraction(1, 10**17)
    minimum = int(MIN_BITS / upper) // RESERVE_WIDTH
    maximum = int((MAX_BITS + 1) / LOG) // RESERVE_WIDTH
    overhead = 3 + int(upper * RESERVE_WIDTH) + 1 + 2 * maximum + 2
    assert (minimum, maximum, overhead) == (12065, 12735, 51444)
    return log2(3) - overhead / (minimum * RESERVE_WIDTH)


def count(code, timing, path):
    wide = sum(linked.opcode(code[i]).startswith(("IMAD.WIDE", "IMAD.HI")) for i in path)
    return np.array([*linked.tally(path, timing), wide], dtype=np.int64)


def overhead(code, timing, end, epochs, banks):
    """Apply the binary preload and one-poll paths to a specified dispatch."""
    entry = [*range(7), *range(42, 51)]
    bank_header = list(range(7, 18)) * 10
    bank_body = (list(range(18, 22))*10 + list(range(22, 25))*9 +
                 list(range(25, 33))*8 + list(range(33, 42))*2)
    each = [51, 52, *range(end+1, end+4)]
    other = [*range(end+4, end+9), *range(53, 62), *range(65, 69), 109, 110, 114]
    warps = 2 * GROUP * BLOCKS
    parts = ((warps, entry), (2*BLOCKS, bank_header), (banks, bank_body),
             (warps*epochs, each), (warps*(epochs-1), other), (BLOCKS*(epochs-1), range(69, 103)))
    return sum(n * count(code, timing, path) for n, path in parts)


def anchor(folder, d, probes):
    """Price the linked binary step and infer the non-carry cost of a 17-field proxy."""
    checked = linked.profile(folder, d)["sum"]
    bodies, schedules, _, (frequency, banks) = linked.native(folder)
    mid, = [name for name in bodies if "middle" in name]
    middle = count(bodies[mid], schedules[mid], range(bodies[mid].index("EXIT")+1))
    assert tuple(middle) == (1286, 2746, 55, 276)
    assert tuple(45056*middle[:3]) == checked["middle"]

    values = []
    for a in (1, 3):
        name, = [s for s in bodies if "pipeline" in s and f"ILi{a}E" in s]
        code, timing = bodies[name], schedules[name]
        paths, _ = linked.paths(code)
        costs = {key: count(code, timing, path) for key, path in paths.items()}
        end = paths["C"][-1]
        common = overhead(code, timing, end, 142, banks)
        resident = common + sum(n*costs[key] for key, n in frequency.items())
        assert tuple(resident[:3]) == checked["resident"+str(a)]
        old = resident + 45056*middle

        carry = sum(frequency[k]*costs[k] for k in ("seed", "skip", "C"))
        transfer = carry - probes[a][2]
        slots = EPOCHS * BLOCKS * GROUP
        assert (slots - 2*MIDDLE, slots - ACTIVE) == (256, 73984)
        fixed = overhead(code, timing, end, EPOCHS, 2*BLOCKS)
        fixed += MIDDLE*(costs["I"] + costs["F"] + middle)
        fixed += (slots - 2*MIDDLE)*costs["idleI"] + (slots - ACTIVE)*costs["idleC"]
        values.append((old, fixed + transfer))
    assert np.array_equal(values[0], values[1])
    return values[0]


def prices(v):
    visits, spacing, waits, wide = v
    return np.array([visits, spacing, waits, wide, visits+wide])


def octet_sensitivity():
    # Two D=8 terminals per lane. Freeze the rest of the transform.
    raw = 2 * (52 - 36)
    finishes = 16
    twists = 2 * (6 - 4)
    visits = raw + 2*finishes + 3*twists
    wide = raw + finishes + twists
    return np.array([visits, wide, visits+wide])


def budget(root, controls):
    with TemporaryDirectory() as tmp:
        stage(Path(tmp))
        assert native.fingerprint(Path(tmp), PROBES) == native.fingerprint(root, PROBES)
    for d in CASES:
        binary, fixed = [], []
        for arm in BINARY:
            probes = profiles(root, f"{d}/{arm}")[""]
            step, rest = anchor(controls / str(d) / arm, d, probes)
            binary.append(prices(step))
            fixed.append(prices(rest))
        limit = allowance()*np.min(binary, axis=0) - np.max(fixed, axis=0)
        for arm in TERNARY:
            for pair, versions in sorted(profiles(root, f"{d}/{arm}").items()):
                cost = np.max([prices(row[2]) for row in versions.values()], axis=0)
                room = (limit-cost) / MIDDLE
                print("Room per middle warp", d, arm, pair, *[round(v, 4) for v in room])
                after = room[[0, 3, 4]] - octet_sensitivity()
                print("D8 residual visits, wide, sum", d, arm, pair, *[round(v, 4) for v in after])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path, help="compiled native carry probes")
    cli.add_argument("controls", type=Path, help="compiled compact lift controls")
    args = cli.parse_args()
    budget(args.root, args.controls)
