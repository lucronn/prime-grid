"""Price the actual sm_75 warp paths in a local-128 transform interval."""

from collections import Counter
from itertools import product
from pathlib import Path
from sys import argv

from gfn_discovery_direct_paths import target, visit
from gfn_family_local128_native import ARMS, manifest
from gfn_family_wide_native import read, tally
from gfn_fourth_link_cost import BASE, LENGTH, MIDDLE, interval, profile, total
from gfn_skip_counts import opcode

DIGEST = {
    "K12": "82f206513372cf3c92a9811d3a0c1f9528b15866b5bdb9a17289377c4a283465",
    "K16": "e723cdaad42df07f89e0d9faf4ff18f713adb91e2fe586f89380c531eef1849a",
    "B12": "3ba4eb288d3dcfa50854da1b1575471ddd8675f9b8eed99e4b71d966cf7d2277",
    "B16": "613b4c240d8833b9457caba545845f506162fea256b852adf309774e6459e8db",
    "outer": "82ff9fe0fb1d42343edda992d1a9b3b2e515960e33a85e0032be1bdb76d9b74f",
}
MIB = 1 << 20


def local_bytes(body, path, kind):
    ops = [opcode(body[i]) for i in path if opcode(body[i]).startswith(kind)]
    assert set(ops) <= {"STL", "STL.64", "LDL", "LDL.LU", "LDL.LU.64"}
    return sum(8 if op.endswith(".64") else 4 for op in ops)


def middle(arm, body, timing, usage):
    registers, shared, frame, stores, loads = usage
    assert registers == 64 and shared == 0
    assert frame == (88 if arm[0] == "K" else 184)
    stop = body.index("EXIT")
    branches = [i for i in range(stop) if body[i].startswith("@") and opcode(body[i]) == "BRA"]
    assert branches[:3] == [40, 44, 47] and len(branches) == 8
    assert "0x3" in body[23] and "0x1," in body[42] and "0x2," in body[45]
    assert [s.split(", ")[-2] for s in body if s.startswith("ISETP.GE.")] == [
        "0x100", "0x200", "0x300", "0x200", "0x300"]
    # The first test for lane >= 256 is shared by both vector sites.
    # The load uses selects for lane groups 2 and 3. The store branches.
    a, b, c, d, e = branches[3:]
    fetch = ([a], [b], [], [])
    write = ([c], [d], [e], [])
    routes = []
    for order, quarter in product(range(4), repeat=2):
        front = ([40], [44], [], [47])[order]
        jumps = front + fetch[quarter] + write[quarter]
        path = visit(body, 0, stop, jumps)+[stop]
        ops = Counter(opcode(body[i]) for i in path)
        assert ops["SHFL.BFLY"] == int(arm[1:])+16
        assert ops["LDS.U.128"] == ops["STS.128"] == 8
        assert ops["LDS.U"] == ops["STS"] == 32
        assert ops["BAR.SYNC"] == 2 and ops["WARPSYNC"] == 0
        assert local_bytes(body, path, "STL") == stores
        assert local_bytes(body, path, "LDL") == loads
        routes.append(tally(path, timing))
    assert MIDDLE == 128*11*32
    grid = total(*((MIDDLE//16, route) for route in routes))
    print(arm, "mean", tuple(t/MIDDLE for t in grid), "ranges",
          [(min(x), max(x)) for x in zip(*routes)], "spill MiB", (stores+loads)*MIDDLE*32/MIB)
    return grid


def recount(body, timing):
    """Count issuing warps directly over each section, independent of traversal."""
    weights = [1280]*1896 + [65536]*1715 + [64256]*2
    for start, stop, warps in (
        (21,588,240), (592,597,240), (599,1073,240), (1080,1349,320), (1368,1402,40),
        (1899,2203,45056), (2206,2547,45056), (3016,3329,45056), (3334,3601,45056),
        (593,596,0), (1353,1354,0), (1355,1358,0), (1402,1408,0),
        (1412,1415,0), (2235,2238,0), (3096,3099,0),
    ):
        weights[start:stop] = [warps]*(stop-start)
    assert len(weights) == 3613
    assert sum(n for i,n in enumerate(weights) if opcode(body[i]) in ("LDL","STL")) == 205824
    assert sum(n for i,n in enumerate(weights) if opcode(body[i]) == "BAR.SYNC") == 267264
    # Shared roots start at byte 0xbe00. The last halo warp per CTA is half full.
    sizes = {"LDS.U": 4, "LDS.U.64": 8, "LDS.U.128": 16}
    reads = 0
    for i, warps in enumerate(weights):
        if opcode(body[i]) in sizes and "+0xbe" in body[i]:
            lanes = 40*176 if i<1073 else warps*32
            reads += lanes*sizes[opcode(body[i])]
    assert reads == 40*176*192 + 45056*32*388
    print("Exterior root lane reads MiB", reads/MIB)
    return (sum(weights), sum(w*timing[i][0] for i,w in enumerate(weights)),
            sum(w for i,w in enumerate(weights) if timing[i][1]))


def exterior(body, timing):
    # One successful grid poll. Charge warp 5 for the full set of sites
    # issued by its sixteen active halo lanes. Warp 0 includes the leader.
    assert [i for i, s in enumerate(body) if opcode(s) == "EXIT"] == [1421, 3610]
    assert target(body[3612]) == 1896
    assert [target(body[i]) for i in (20, 591, 598, 1079, 1237, 1367, 1401)] == [
        588, 597, 1073, 1349, 1349, 1408, 1408]
    assert [target(body[i]) for i in (1898, 2205, 2611, 3015, 3333)] == [
        2203, 2547, 2647, 3329, 3601]
    assert [body[i].split(", ")[-2] for i in (8, 12, 1078, 1897)] == [
        "0xaf", "0xbf", "0xff", "0x2bf"]
    assert all(body[i] == "BAR.SYNC 0x0" for i in (19,1076,1358,1415,2204,2549,3014,3331))
    setup = []
    for warp in range(32):
        jumps = [1352, 1401 if warp == 0 else 1367]
        if warp >= 6:
            jumps.extend((20, 591, 598))
        if warp >= 8:
            jumps.append(1079)
        # At 1237 and 2611 one parity of the lanes issues the fall-through.
        path = visit(body, 0, 1421, jumps) + list(range(1421, 1896))
        assert (1389 in path) == (warp == 0)
        assert (1240 in path) == (warp < 8)
        assert local_bytes(body, path, "STL") == 16 and local_bytes(body, path, "LDL") == 0
        setup.append(tally(path, timing))

    paths = []
    loads = 0
    for warps, jumps in ((22, []), (10, [1898, 2205, 3015, 3333])):
        path = visit(body, 1896, 3610, jumps) + [3610]
        ops = Counter(opcode(body[i]) for i in path)
        assert ops["BAR.SYNC"] == 4 and ops["SHFL.IDX"] == 7
        assert ops["LDG.E.SYS"] == ops["STG.E.SYS"] == (0 if jumps else 16)
        assert ops["LDL"] == (1 if jumps else 4) and not ops["STL"]
        assert 2644 in path
        loads += warps*32*local_bytes(body, path, "LDL")
        paths.append((warps, tally(path, timing)))
    prefix = total(*((1, cost) for cost in setup))
    loop = total(*paths)
    back = tally([3611, 3612], timing)
    def block(n):
        return total((1, prefix), (n, loop), ((n-1)*32, back))
    grid = total((8, block(52)), (32, block(51)))
    assert grid == total((40, prefix), (2048, loop), ((2048-40)*32, back))
    assert grid == recount(body, timing)
    print("Exterior setup, loop, short, long", prefix, loop, block(51), block(52))
    print("Exterior grid", grid, "spill MiB", (40*1024*16+2048*loads)/MIB)
    return grid


def analyze(root, base_folder):
    manifest(root, ARMS)
    base, _ = profile(base_folder)
    assert base["exit1"] == base["exit3"]
    assert interval(base, 0, 1) == interval(base, LENGTH-1, 3) == BASE
    interiors, fixed, boundaries = {}, [], []
    for arm in ARMS:
        code, timing, usage, digest = read(root/arm, kernel_count=7 if arm=="outer" else 1)
        assert digest == DIGEST[arm]
        for name, body in code.items():
            regs, shared, frame, stores, loads = usage[name]
            if arm != "outer":
                interiors[arm] = middle(arm, body, timing[name], usage[name])
            elif "pipeline" in name:
                assert usage[name] == (64, 0, 16, 16, 16)
                factor = 1 if "Li1" in name else 3
                boundaries.append((factor, exterior(body, timing[name])))
            else:
                assert regs <= 64 and frame == stores == loads == 0
                column = "columns" in name
                assert shared == (4096 if column else 512)
                path = range(body.index("EXIT")+1)
                assert all(not opcode(body[i]).startswith(("BR","CALL")) for i in path)
                assert body.count("BAR.SYNC 0x0") == 1
                cost = tally(path, timing[name])
                print(name, "per warp", cost)
                fixed.append((MIDDLE if column else 65536, cost))
    assert len(fixed)==5 and len(boundaries)==2
    for arm, step in interiors.items():
        for factor, boundary in sorted(boundaries):
            internal = total((LENGTH, step), (LENGTH-1, boundary))
            cost = total((1, internal), *fixed, (1, base["exit1"]))
            change = tuple(round(100*(x/y-1), 6) for x,y in zip(cost, BASE, strict=True))
            print(arm, factor, "internal", internal, "interval", cost, "change %", change)
            assert all(x>y for x,y in zip(internal, BASE, strict=True))
            if arm == "K12":
                free = internal[0]-45*MIDDLE*LENGTH-205824*(LENGTH-1)
                print("Free local instructions and endpoints, visits %", 100*(free/BASE[0]-1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable disassembly checks")
    analyze(Path(argv[1]), Path(argv[2]))
