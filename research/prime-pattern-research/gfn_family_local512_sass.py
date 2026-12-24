"""Count paired 512-row sm_75 warp paths and pre-cache sectors on the public fixture."""

from collections import Counter
from pathlib import Path
from sys import argv

from gfn_discovery_direct_paths import target, visit
from gfn_family_local512_native import ARMS, manifest
from gfn_family_local512_pair import (
    BANK,
    FIELDS,
    MIB,
    N,
    auxiliary,
    columns,
    conversion,
    data_costs,
    middle,
    middle_roots,
)
from gfn_family_wide_native import read, tally
from gfn_fourth_link_cost import BASE, LENGTH, MIDDLE, interval, profile, total
from gfn_skip_counts import opcode

DIGEST = {
    "outer": "f5f8baf34c603919d177f57120593397c7b322a6d2042fcc59a33cfa070ac53e",
    "fresh": "281613a7c87db067c1c367c6c3cbacfaa3c7aa831f79ea93cb523efce891d22b",
    "skew": "b27e2a724b279487c90bebf6bc7e8e747b0b71838bb8a3d1f063e97883201a60",
    "convert": "32926fd48e4977c8c34c5ae205293b06eca7274b72f9e4e6f1f3b625de9fee9e",
    "plain": "9b55c6c3070982ee662915b958c6746e209f6b6130c99e1d6a1e086409905484",
    "packed": "2655986c5a54988f0a3844ef6c167c4b787e50f41023b6c34e15a37c155764e8",
    "wide": "eaabf9b260e345fcdb4da100bf8da1c4b705a0dbbcc8b491fabe79fc36a3c09b",
    "wide_packed": "ea2efe5ef659597d21eff3cc627a6886df8f8bb4e81531ca6206cc579875c98d",
    "B": "67740c9bfcda68be1bfdb1996bb3a8ffa44626221099b97614b299af571dac90",
}
# Indices of the two halo skips, grid validity branch, successful poll,
# loop start, four transform skips and back edge in the pinned native images.
PATHS = {
    "outer": ((15, 352), 1022, 1067, 1326, (1326, 1613, 2423, 2742), 3024),
    "fresh": ((12, 355), 1040, 1085, 1115, (1119, 1464, 2387, 2768), 3103),
    "skew": ((16, 342), 983, 1027, 1201, (1201, 1474, 2262, 2553), 2823),
}
LOCAL_SITES = {
    "outer": 44 * 1280 + 70 * 45056 + 65536,
    "fresh": 3 * 1280 + 45056 + 3 * 65536 + 2 * 64256,
    "skew": 16 * 1280 + 15 * 45056 + 65536,
}


def straight(body, timing):
    path = range(body.index("EXIT") + 1)
    ops = Counter(opcode(body[i]) for i in path)
    assert not any(op.startswith(("BR", "CALL", "JMP", "RET")) for op in ops)
    return ops, tally(path, timing)


def center(arm, body, timing, usage):
    ops, cost = straight(body, timing)
    if arm == "B":
        assert usage == (80, 17408, 0, 0, 0)
        assert ops["LDG.E.SYS"] == ops["STG.E.SYS"] == 16
        assert cost == (1286, 2746, 55)
        return total((MIDDLE, cost)), 8 * N * FIELDS + middle(True, False)
    wide = arm.startswith("wide")
    packed = "packed" in arm
    spill = 8 if arm == "plain" else 0
    assert usage == (128, 34880, spill, spill, spill)
    assert ops["BAR.SYNC"] == 4
    assert ops["STL.64"] == ops["LDL.LU.64"] == int(bool(spill))
    moves, width = (16, "64") if wide else (128, "U8")
    assert ops[f"LDG.E.{width}.SYS"] == ops[f"STG.E.{width}.SYS"] == moves
    # Two rows share one header and one unit. The 48 twins and 8 singles
    # each cost one or two sectors. Six deep loads use four sectors each.
    assert ops["LDG.E.128.CONSTANT.SYS"] == 48
    assert ops["LDG.E.64.CONSTANT.SYS"] == 8 + 1
    assert ops["LDG.E.CONSTANT.SYS"] == 6 + 1
    assert sum(n for op, n in ops.items() if op.startswith("LDG.")) == moves + 64
    roots = 56 * (1 if packed else 2) + 6 * 4 + 2
    sectors = 2 * moves * 8 + roots + 2 * spill
    warps = 128 * 11 * 16
    assert warps * 2 == MIDDLE
    print(
        arm,
        "per warp",
        cost,
        "image sites each way",
        moves,
        "root sectors",
        roots,
        "MiB",
        warps * 32 * sectors / MIB,
    )
    return total((warps, cost)), warps * 32 * sectors


def conversions(code, times, usage):
    terms = []
    for name, body in code.items():
        image = "convert_image" in name
        reg, shared, frame, stores, loads = usage[name]
        assert shared == (1024 if image else 2048) and reg <= 20
        assert frame == stores == loads == 0
        ops, cost = straight(body, times[name])
        assert ops["BAR.SYNC"] == 1
        assert sum(n for op, n in ops.items() if op.startswith(("LDG.", "STG."))) == 2
        if "ILb1Et" not in name:  # No draw unpack.
            terms.append((N * (FIELDS if image else 1) // 32, cost))
    assert len(terms) == 5
    print("Conversion grid", total(*terms))
    return total(*terms)


def exterior(arm, body, timing, usage):
    halo, valid, poll, start, skips, back = PATHS[arm]
    assert (
        usage
        == {"outer": (64, 0, 176, 176, 284), "fresh": (64, 0, 8, 16, 20), "skew": (64, 0, 64, 64, 64)}[
            arm
        ]
    )
    assert 1024 * usage[0] == 65536
    assert (1088 if arm == "skew" else 1024) * 11 * 4 + 512 * 7 * 4 <= 65536
    early, stop = [i for i, s in enumerate(body) if opcode(s) == "EXIT"]
    assert early < start < stop < back and target(body[back]) == start
    assert body[valid + 1] == "BPT.TRAP 0x1" and target(body[valid]) == valid + 2
    leader = valid + 10
    assert target(body[leader]) == target(body[poll])
    assert sum("0x2bf, PT" in s for s in body[:stop]) == (6 if arm == "fresh" else 1)
    assert all(opcode(body[i]) == "BRA" and body[i].startswith("@P") for i in (*halo, *skips))
    # Direct paths. One grid poll, one leader warp per block. Odd-only
    # projection and even-only parity both issue on every carry warp.
    prefix, loop = [], []
    for warp in range(32):
        jumps = [valid, poll if warp == 0 else leader]
        if warp >= 22:
            jumps.extend(halo)
        pre = visit(body, 0, early, jumps) + list(range(early, start))
        prefix.append(tally(pre, timing))
        assert (poll in pre) == (warp == 0)
        path = visit(body, start, stop, skips if warp >= 22 else []) + [stop]
        loop.append(tally(path, timing))
        for section, is_loop in ((pre, False), (path, True)):
            ops = Counter(opcode(body[i]) for i in section)
            assert ops["BAR.SYNC"] == 4
            assert ops["LDG.E.U16.SYS"] == 2
            assert ops["STG.E.U8.SYS"] == int(is_loop)
            assert ops["STG.E.SYS"] == 16 * int(is_loop and warp < 22)
            active = int(warp < 22)
            assert ops["LDG.E.SYS"] == active * (17 + is_loop)
            assert ops["LDG.E.64.SYS"] == active * (5 + 3 * is_loop)
            assert ops["LDG.E.128.SYS"] == active * (14 + 15 * is_loop)
    setup = total(*((1, v) for v in prefix))
    step = total(*((1, v) for v in loop))
    tail = tally(range(stop + 1, back + 1), timing)

    def block(n):
        return total((1, setup), (n, step), ((n - 1) * 32, tail))

    grid = total((8, block(52)), (32, block(51)))
    # Recount by instruction population without following any warp path.
    weights = [1280] * start + [65536] * (stop + 1 - start) + [64256] * (back - stop)
    weights[valid + 1] = 0
    for i in range(leader + 1, target(body[poll])):
        weights[i] = 40 if i <= poll else 0
    (conv,) = [i for i in range(poll, early) if opcode(body[i]) == "BRA.CONV"]
    for i in range(conv + 1, target(body[conv])):
        weights[i] = 0
    for branch in (*halo, *skips):
        for i in range(branch + 1, target(body[branch])):
            weights[i] = 880 if branch in halo else 45056

    def count(indices):
        return (
            sum(weights[i] for i in indices),
            sum(weights[i] * timing[i][0] for i in indices),
            sum(weights[i] for i in indices if timing[i][1]),
        )

    assert grid == count(range(back + 1))
    local = [i for i in range(back + 1) if opcode(body[i]).startswith(("LDL", "STL"))]
    assert all(body[i].split()[0] in ("LDL", "LDL.LU", "STL") for i in local)
    spill = count(local)
    assert spill[0] == LOCAL_SITES[arm]
    assert sum(weights[i] for i in range(back + 1) if opcode(body[i]) == "BAR.SYNC") == 267264
    print(arm, "boundary", grid, "local", spill, "MiB", 128 * spill[0] / MIB)
    optimistic = None
    if arm == "skew":
        exchanges = [
            i for i in range(1802, 2262) if opcode(body[i]) == "SHFL.BFLY" or body[i].startswith("@!P2 ")
        ]
        kinds = Counter(opcode(body[i]) for i in exchanges)
        assert len(exchanges) == 27 and kinds["LDS.U"] == kinds["STS"] == kinds["SHFL.BFLY"] == 7
        # Zero the entire setup, back edge and every loop-local site, then
        # also grant free odd-lane edge transfers and predecessor shuffles.
        keep = [i for i in range(start, stop + 1) if i not in local and i not in exchanges]
        optimistic = count(keep)
        print("Free-edge screen", optimistic, "per-warp transfers", tally(exchanges, timing))
    return grid, spill, optimistic


def compare(root):
    manifest(root)
    base, _ = profile(root / "linked/base")
    assert base["exit1"] == base["exit3"]
    assert interval(base, 0, 1) == interval(base, LENGTH - 1, 3) == BASE
    edges, steps = {}, {}
    for arm in ARMS:
        count = {"B": 3, "convert": 6}.get(arm, 2 if arm in PATHS else 1)
        code, times, usage, digest = read(root / arm, kernel_count=count)
        assert digest == DIGEST[arm]
        if arm == "convert":
            extra = conversions(code, times, usage)
        for name, body in code.items():
            if "middle" in name:
                steps[arm] = center(arm, body, times[name], usage[name])
            elif "pipeline" in name:
                factor = 1 if "Li1" in name else 3
                edges[arm, factor] = exterior(arm, body, times[name], usage[name])
    control, control_bytes = steps.pop("B")
    assert control == base["middle"]
    middle_roots()
    old, _, _ = data_costs()
    old_edge = sum(old.values()) - old["roots"] + 12090 * 32
    baseline = LENGTH * control_bytes + (LENGTH - 1) * old_edge
    assert baseline == 40_070_163_366 * 32
    # One base-32 single, seven twins, other uniform roots. Header and
    # negative modulus cost three more sectors inverse, two more forward
    # where a 128-bit load includes both header and first root.
    assert columns(2)[1] == 70 * 32
    roots = (MIDDLE + 880) * 73 + MIDDLE * 72
    image = 64 * (2 * MIDDLE + 880)
    global_bytes = (image + roots) * 32 + auxiliary()
    assert global_bytes == 12_752_368 * 32
    for mode in PATHS:
        for factor in (1, 3):
            edge, local, optimistic = edges[mode, factor]
            resident = global_bytes + 128 * local[0]
            for arm, (step, amount) in steps.items():
                work = base | {"middle": step, "resident1": edge, "resident3": edge}
                trial = total((1, interval(work, 0, factor)), (1, extra))
                free = total((1, trial), (1 - LENGTH, local))
                setup = conversion() - (0 if "packed" in arm else 2 * BANK * FIELDS)
                bill = (LENGTH - 1) * resident + LENGTH * amount + setup
                assert bill % 32 == 0
                changes = tuple(round(100 * (x / y - 1), 6) for x, y in zip(trial, BASE, strict=True))
                print(
                    mode,
                    factor,
                    arm,
                    "interval",
                    trial,
                    "change %",
                    changes,
                    "sectors",
                    bill // 32,
                    "change %",
                    round(100 * (bill / baseline - 1), 6),
                )
                if arm.startswith("wide"):
                    print(
                        "Free local sites %",
                        tuple(round(100 * (x / y - 1), 6) for x, y in zip(free, BASE, strict=True)),
                    )
                    assert free[1] > BASE[1]
                    if optimistic is not None:
                        best = total((LENGTH, step), (LENGTH - 1, optimistic))
                        print(
                            "Free endpoints, conversions, setup, back, local, exchange",
                            best,
                            "spacing change %",
                            100 * (best[1] / BASE[1] - 1),
                        )
                        assert best[1] > BASE[1]
                else:
                    assert bill > baseline


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native checks")
    compare(Path(argv[1]))
