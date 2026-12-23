"""One K or resident inverse/carry/forward boundary, excluding their common middle.

Count distinct 32-byte sectors per warp instruction before cache reuse. Assume
aligned buffers, a single load per Root or RootTwin and one vector instruction
for each resident draw, parity-half and output group. Keep q loads separate.
The first model excludes grid traffic, constants, reloads, spills and timing.
With three build directories also verify native widths, spills and warp paths.
"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path


ROWS, PITCH, FIELDS, BLOCKS = 512, 4096, 11, 40
N = ROWS*PITCH
MIB = 1 << 20
GROUPS = PITCH//8
MAIN_WARPS = 2*FIELDS*N//(32*16)
SEED_WARPS = BLOCKS*FIELDS*2


def request(addresses, size):
    """All aligned operands here fit inside one sector."""
    sectors = set()
    for address in addresses:
        assert address % size == 0 and address % 32 + size <= 32
        sectors.add(address//32)
    return 32*len(sectors)


def roots(lane, inverse):
    """Byte offsets and vector widths from gfn_twinned_roots.py."""
    root_rows = 2+32+512+8192
    twins = 8*(131072+3*root_rows+10-14*root_rows)
    assert twins % 32 == 0 and 2831232 % 32 == 0  # Field stride.
    yield 8, 8
    for base, i in ((2, (lane>>4)&1), (32, lane//16)):
        prior = (base-2)//15
        yield 8*(2+2*prior+inverse*base+i), 8
        mirror = base-1-i
        for plane, indices in ((inverse, (i,)), (2+inverse, (i, mirror)),
                               (4+inverse, (i, mirror)), (6, (i, mirror))):
            for index in indices:
                yield twins+16*(7*prior+plane*base+index), 16


def columns(width):
    """Visit every warp in a field, including the narrow two-column prelude."""
    counts = set()
    for warp in range(width):
        lanes = []
        for t in range(32*warp, 32*warp+32):
            row = ((t>>4)&1) + 2*((t%16)//width) + warp*(32//width)
            lanes.append(row*16+t%width)
        # The high 15 registers add multiples of 1024 words. Seed loads
        # start two words before an eight-word boundary, including wrap.
        start = 6 if width == 2 else 0
        data = request((4*(start+32*(lane//16)+lane%16) for lane in lanes), 4)
        for inverse in (0, 1):
            vector = scalar = 0
            for site in zip(*(roots(lane, inverse) for lane in lanes)):
                offsets, sizes = zip(*site)
                size, = set(sizes)
                cost = request(offsets, size)
                vector += cost
                scalar += cost*(size//4)
            counts.add((16*data, vector, scalar))
    result, = counts
    return result


def data_costs():
    k, strip, seed = map(columns, (16, 8, 2))
    assert [tuple(x//32 for x in c) for c in (k, strip, seed)] == [
        (64, 17, 62), (64, 25, 92), (256, 70, 266)]
    # K writes and reads the intermediate image twice. Each carry warp
    # owns one 32-word line. Seed warp lanes are paired by predecessor row.
    lanes = range(32)
    positions = [((t//2)*PITCH-2+t%2) % N for t in lanes]
    halo_image = request((4*((t//2*32-2+t%2) % (ROWS*32)) for t in lanes), 4)
    halo_draw = request((2*i for i in positions[1::2]), 2)
    halo_parity = 2*request((i//2 for i in positions[::2]), 1)
    baseline = dict(
        image=2*MAIN_WARPS*k[0] + 2*FIELDS*(N//32)*request((4*i for i in lanes), 4),
        draws=(N//32)*request((2*i for i in lanes), 2),
        parity=(N//32)*(2*request(range(16), 1)+request(lanes, 1)),
        halo_image=(ROWS//16)*FIELDS*halo_image,
        halo_aux=(ROWS//16)*(halo_draw+halo_parity),
    )
    # One resident lane per row. The neighboring rows are a full pitch
    # apart even after halving the parity index.
    rows = [r*PITCH for r in lanes]
    starts = [96*b+8*min(b, 32) for b in range(BLOCKS+1)]
    assert starts[-1] == PITCH
    assert Counter((b-a)//8 for a, b in zip(starts, starts[1:])) == {13: 32, 12: 8}
    halo_aux = 0
    for first in starts[:-1]:
        prior = [(r+first-2) % N for r in rows]
        halo_aux += request((2*(i+1) for i in prior), 2)+2*request((i//2 for i in prior), 1)
    warps = GROUPS*(ROWS//32)
    resident = dict(
        image=MAIN_WARPS*strip[0],
        draws=warps*request((2*r for r in rows), 16),
        parity=warps*(2*request((r//2 for r in rows), 4)+request(rows, 8)),
        halo_image=SEED_WARPS*seed[0],
        halo_aux=(ROWS//32)*halo_aux,
    )
    assert sum(baseline.values()) == 538*MIB+224*1024
    assert sum(resident.values()) == 216*MIB+768*1024
    baseline.update(roots=MAIN_WARPS*k[1], halo_roots=0)
    resident.update(roots=MAIN_WARPS*strip[1], halo_roots=SEED_WARPS*seed[1])
    scalar_roots = MAIN_WARPS*strip[2]+SEED_WARPS*seed[2]
    return baseline, resident, scalar_roots


def shared_and_sync():
    # One transpose per direction. In K, each carry passes six words,
    # with seven seed writes per row and a shared seed read by all lanes.
    image = 4*N*FIELDS
    k_read = 2*image+4*(6*N+32*ROWS)
    k_write = 2*image+4*(6*N+7*ROWS)
    # Each direction also exchanges the stripe, including all seed fields.
    strip_one_way = 4*image+2*(4*BLOCKS*2*ROWS*FIELDS)
    print("Shared lane MiB (read, write) K", k_read/MIB, k_write/MIB,
          "resident", strip_one_way/MIB, strip_one_way/MIB)
    # Count explicit 512-thread arrivals as groups, outside grid.sync().
    # Resident has two barriers per batch, four forward scatters and one
    # carry fence per group. The two seed batches only run once per block.
    batches = (FIELDS+1)//2
    k_barriers = MAIN_WARPS//16+ROWS//16
    strip_barriers = 4*BLOCKS+GROUPS*(4*batches+4+1)
    print("Grid syncs, 512-thread barriers, warp fences K", 142-1, k_barriers, N//32,
          "resident", 1, strip_barriers, 0)
    slots = 2*GROUPS*batches*16 + BLOCKS*2*16
    print("Column warp slots unused K", 142*BLOCKS*16-MAIN_WARPS,
          "resident", slots-MAIN_WARPS-SEED_WARPS)


def audit():
    baseline, resident, scalar = data_costs()
    print("Ideal MiB                 K        original      saved")
    for item in [*baseline, "total"]:
        a, b = [sum(cost.values()) if item == "total" else cost[item]
                for cost in (baseline, resident)]
        print(f"{item:14} {a/MIB:12.6f} {b/MIB:12.6f} {(a-b)/MIB:12.6f}")
    # Header sensitivity. Four scalar q/-q reads account for the remaining
    # 16 B of K's 328 B/lane after 64 B of input and 31 eight-byte roots.
    gain = sum(baseline.values())-sum(resident.values())
    print("Saved MiB, four q reads per warp in both", (gain-4*32*SEED_WARPS)/MIB)
    stress = gain+resident["roots"]+resident["halo_roots"]-scalar
    stress -= 4*32*(MAIN_WARPS+SEED_WARPS)
    print("Saved MiB, scalar resident roots and four q reads vs free K q", stress/MIB)
    # Each additional draw or output instruction touches a sector per row.
    # Both parity input halves are already 32-bit. Compare splitting the
    # 16-byte draw and 8-byte output into words or into individual digits.
    extra = GROUPS*ROWS*32
    words = stress-((4-1)+(2-1))*extra
    digits = stress-2*(8-1)*extra
    print("Saved MiB, same stress plus draws and output split by word / digit",
          words/MIB, digits/MIB)
    assert words > 0 > digits
    # Interleave pairs at the former image addresses. Each column
    # instruction touches eight sectors on each of four traversals.
    paired = request((4*(32*(lane//4)+2*(lane%4)) for lane in range(32)), 8)
    staging = paired*(N//32)*2*4
    assert staging == 128*MIB
    print("Four-field staging MiB, ideal saving without headers", staging/MIB, (gain-staging)/MIB)
    shared_and_sync()


def spill_requests(body):
    """Original sm_75 build. Price each unpredicated 32-bit local reference."""
    from gfn_skip_counts import opcode

    assert len(body) == 12784 and body[11896] == "BRA 0x7e20"
    assert "0x1ff" in body[8] and "0xff," in body[5168]
    half = set()
    for branch in (5169, 5436, 8438, 8743):
        assert body[branch].startswith("@P0 BRA ")
        half.update(range(branch+1, int(body[branch].split()[-1], 16)//16))
    counts = Counter()
    for i, line in enumerate(body):
        op = opcode(line)
        if not op.startswith(("LDL", "STL")):
            continue
        assert op in ("LDL", "LDL.LU", "STL") and line.startswith(op)
        assert "[R1" in line and i < 11896
        phase = "once" if i < 0x7e2 else "half" if i in half else "full"
        counts[phase, op[:3]] += 1
    assert counts == {("once","STL"): 38, ("full","STL"): 56,
                      ("full","LDL"): 212, ("half","LDL"): 31}
    return 4*ROWS*(38*BLOCKS+GROUPS*(56+212)+GROUPS//2*31)


def four_work(body, timings):
    """Converged warp paths for the pinned four-field build, one successful poll."""
    from gfn_discovery_direct_paths import visit
    from gfn_skip_counts import opcode

    assert len(body) == 16888 and body[13114] == "BRA 0x7050"
    assert body[1796] == body[13113] == "@P0 EXIT"
    assert "0xbf," in body[717] and "0xff," in body[5561] and "0xff," in body[8925]
    counts = Counter()
    # Only the first warp issues the atomic and successful poll. Warps
    # six through fifteen skip both halves of the second seed batch.
    for warps, jumps in ((1,[1738,1782]), (5,[1738,1748]), (10,[723,1023,1738,1748])):
        path = visit(body,0,1796,jumps)+[1796]
        counts.update({pc: BLOCKS*warps for pc in path})
    # Only eight warps execute the field-10 inverse and forward.
    for jumps in ([], [5583,5878,8946,9302]):
        path = visit(body,1797,13113,jumps)+[13113]
        counts.update({pc: GROUPS*8 for pc in path})
    counts[13114] = (GROUPS-BLOCKS)*16
    ops = Counter()
    for pc, multiplicity in counts.items():
        ops[opcode(body[pc])] += multiplicity
    forward = MAIN_WARPS//2
    inverse = forward+SEED_WARPS
    groups = GROUPS*16
    assert ops["LDG.E.SYS"] == 17*inverse+forward+2*groups
    assert ops["LDG.E.64.SYS"] == 5*inverse+3*forward+32*groups
    assert ops["LDG.E.128.SYS"] == 14*inverse+15*forward+groups
    assert ops["STG.E.64.SYS"] == 33*groups and ops["STG.E.SYS"] == 16*forward
    assert ops["LDG.E.U8.SYS"] == 2*BLOCKS*16 and ops["LDG.E.U16.SYS"] == BLOCKS*16
    assert ops["BAR.SYNC"] == (15008+2*BLOCKS)*16
    assert not any(op.startswith(("LDL","STL")) for op in ops)
    return (sum(counts.values()), sum(n*timings[i][0] for i,n in counts.items()),
            sum(n*bool(timings[i][1]) for i,n in counts.items()))


def native(reference, original, four):
    from gfn_discovery_resident_native import CASES, inspect, sources
    from gfn_discovery_signed_traffic import image

    for root, layout in ((original, "original"), (four, "four")):
        sources(root, False, layout)
    measurements = set()
    for case in CASES:
        with redirect_stdout(None):
            paths, _, protocol, _, table = image(reference, case, "skipped")
            rejected, old, _ = inspect(original/case/"parity")
            passed, new, times = inspect(four/case/"parity")
        assert not rejected and passed
        prior = tuple(int(n+141*BLOCKS*c) for n,c in zip(table["sum"],protocol,strict=True))
        # A tile warp in K touches a single sector at each root site.
        for direction, count in (("I",21), ("F",19)):
            assert sum(n for op,n in paths[direction].items() if op.startswith("LDG.")) == count+16
        for symbol, code in new.items():
            if "pipeline" in symbol:
                measurements.add((prior, four_work(code,times[symbol]), spill_requests(old[symbol])))
    (base, changed, spilled), = measurements
    print("K and four, warp visits, encoded spacing and wait sites", base, changed)
    # The inverse uses 20 root/header instructions and the forward 19.
    # Base 32 splits eight extra sectors in the body and 53 in the halo.
    k = 538.21875 + 32*(21+19)*(MAIN_WARPS//2)/MIB
    resident = 216.75 + 32*((28+27)*(MAIN_WARPS//2)+73*SEED_WARPS)/MIB
    print("Modeled requests MiB, K, original including spills, four including staging",
          k, resident+spilled/MIB, resident+128)
    print("Four-field saving MiB and percent", k-resident-128, 100*(k-resident-128)/k)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable address checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", nargs=3, type=Path, metavar=("K","ORIGINAL","FOUR"))
    args = parser.parse_args()
    audit()
    if args.native:
        native(*args.native)
