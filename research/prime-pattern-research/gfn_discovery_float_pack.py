"""Audit a 24-bit T4 work image for four small fields and eight ordinary fields."""

from collections import Counter
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import RUNTIME, kernels


ROWS, PITCH, WIDTH = 512, 4096, 16
N = ROWS*PITCH
FIELDS, HALF_TILES, BLOCKS = 12, PITCH//WIDTH, 40
JOBS = FIELDS*HALF_TILES
EPOCHS = ceil(2*JOBS/BLOCKS)
MIB = 1 << 20


def dispatch():
    """Two independent 2048-column streams, each assigned 16 carry blocks."""
    # Events alternate the two streams. The last half of each stream must
    # already be available at bootstrap for the other stream's two inputs.
    order = [event//2+128*(event%2) for event in range(HALF_TILES)]
    inverse_order = order[-2:]+order[:-2]
    start = []
    for j in range(HALF_TILES):
        due = FIELDS*min(j+3, HALF_TILES)
        prior = start[j-2] if j >= 2 else 0
        start.append(max(ceil(due/BLOCKS), ceil((2*due-104)/BLOCKS), prior+1))
    assert start == sorted(start)
    inverse, forward = {}, {}
    peak = 0
    for e in range(EPOCHS):
        work = min(BLOCKS*(e+1), 2*JOBS)
        due = FIELDS*min(2+sum(t <= e+1 for t in start), HALF_TILES)
        ready = FIELDS*sum(t < e for t in start)
        ni = max(len(inverse), due, work-ready)
        nf = work-ni
        assert len(forward) <= nf <= ready and ni <= JOBS
        assert ni+nf-len(inverse)-len(forward) <= BLOCKS
        peak = max(peak, ni-len(forward))
        for k in range(len(inverse), ni):
            inverse[inverse_order[k//FIELDS], k%FIELDS] = e
        for k in range(len(forward), nf):
            forward[order[k//FIELDS], k%FIELDS] = e
    assert len(inverse) == len(forward) == JOBS
    return dict(zip(order, start, strict=True)), inverse, forward, peak


def verify(start, inverse, forward):
    assert all(0 <= t < EPOCHS for t in (*start.values(), *inverse.values(), *forward.values()))
    for arc in (0, 128):
        prev = (arc-1)%HALF_TILES
        for f in range(FIELDS):
            assert inverse[prev, f] < start[arc] < start[prev], "late seed"
        for t in range(arc, arc+128):
            if t > arc:
                assert start[t] > start[t-1], "carry order"
            for f in range(FIELDS):
                assert inverse[t, f] < start[t] < forward[t, f], "column race"
    usage = Counter(inverse.values())+Counter(forward.values())
    assert max(usage.values()) <= BLOCKS and max(usage) < EPOCHS
    assert sum(usage.values()) == 2*JOBS


def reject_damage(start, inverse, forward):
    for arc in (0, 128):
        prev = (arc-1)%HALF_TILES
        for field in range(FIELDS):
            fault = inverse | {(prev, field): start[arc]}
            try:
                verify(start, fault, forward)
            except AssertionError as error:
                assert str(error) == "late seed"
            else:
                raise AssertionError("accepted late seed")
    print("Rejected all 24 delayed seed inputs")


def capacity(limit):
    """Can an ordered two-stream schedule use at most limit live half-fields?

    At equal inverse count, earlier carries and more forwards dominate.
    Advancing up to two ready events preserves the alternating stream order.
    All producers and consumers in one epoch must have disjoint images.
    """
    states = {(0, 0): 0}
    for e in range(EPOCHS):
        best, next_states = {}, {}
        for (i, c), f in sorted(states.items(), reverse=True):
            if f <= best.get(i, -1):
                continue
            best[i] = f
            ready = HALF_TILES if i == JOBS else max(0, i//FIELDS-2)
            advanced = min(c+2, ready)
            if advanced+2*max(EPOCHS-2-e, 0) < HALF_TILES:
                continue
            required = 2*JOBS-BLOCKS*(EPOCHS-e-1)
            first = max(i, required-FIELDS*c)
            last = min(i+BLOCKS, JOBS, limit+f)
            for inv in range(first, last+1):
                out = min(c*FIELDS, f+BLOCKS-(inv-i))
                key = inv, advanced
                next_states[key] = max(out, next_states.get(key, -1))
        states = next_states
    return states.get((JOBS, HALF_TILES)) == JOBS


def row_slot(r):
    return r ^ (17 if (r ^ (r>>4)) & 1 else 0)


def sectors(indices, width):
    return len({width*i//32 for i in indices})


def access_check():
    """One half-tile per job. Other half-tiles start at aligned multiples."""
    for delta in (1, 16):
        seen = set()
        for first in range(ROWS):
            if first & delta:
                continue
            addresses = []
            for r in (first, first+delta):
                physical = r if delta == 1 else row_slot(r)
                addresses.extend(16*physical+c for c in range(16))
            assert [sectors(addresses, w) for w in (1, 2, 4)] == [1, 2, 4]
            assert not seen.intersection(addresses)
            seen.update(addresses)
        assert seen == set(range(8192))

    # Each stream has two seed warps per 32-row block. In the first
    # stream row zero borrows the last two digits of the whole image.
    counts = Counter()
    for arc in (0, 2048):
        starts = set()
        for block in range(16):
            for warp in range(2):
                small, full, draw = [], [], []
                for pair in range(16):
                    row = 32*block+8*warp+pair%8+16*(pair//8)
                    start = row*PITCH+arc
                    starts.add(start)
                    draw.append((start-1)%N)
                    for j in (-2, -1):
                        at = (start+j)%N
                        r, col = divmod(at, PITCH)
                        assert col//16 == (arc//16-1)%256
                        full.append(32*r+col%32)
                        small.append(16*row_slot(r)+col%16)
                for label, data, size in (("large", full, 4), ("low", small, 2),
                                          ("high", small, 1), ("draw", draw, 2)):
                    counts[label] += sectors(data, size)
        assert starts == set(range(arc, N, PITCH))
    assert counts == dict(large=1024, low=1024, high=528, draw=1024)
    seed = 32*(8*counts["large"]+4*(counts["high"]+counts["low"])+counts["draw"])
    control = 8*11*4*N+5*N+32*ROWS*14
    raw = 8*12*4*N+2*N+32*ROWS*13
    packed = 8*(8*4+4*3)*N+2*N+seed
    print("Seed sectors", dict(counts))
    print("Data, draws, parity, bootstrap MiB K / split-free / packed",
          control/MIB, raw/MIB, packed/MIB)
    print("Savings before root changes vs K, vs 12 plain fields MiB",
          (control-packed)/MIB, (raw-packed)/MIB)
    return control, packed


def root_cost(control, packed):
    """Model aligned two-root packets for four-layer runs in both directions.

    Each of the 16 lanes on one start needs 15 roots. Pair the two starts
    at each warp in physical order. Eight aligned 16-byte loads per lane
    then consume eight sectors. Use the spare entry for the depth-zero
    root on the first column run and the field parameters on the next.
    Charge a separate header in the middle. This is the ideal packet
    layout. See gfn_discovery_float_native.py for compiled load counts.
    """
    # For each half-warp the packet contains two (root, ratio) pairs.
    # Two consecutive half-warps read both halves of a single sector.
    for starts in (2, 32, 512, 8192):
        for pair in range(0, starts, 2):
            for packet in range(8):
                pos = packet*starts+pair
                assert sectors((pos, pos+1), 16) == 1
    # The terminal split and wrap use the same value. For inverse roots
    # the lane order reverses. A warp still starts on an aligned boundary.
    terminal = N//16
    for start in range(0, terminal, 32):
        for first in (start, terminal-start-32):
            assert sectors(range(first, first+32), 4) == 4
            assert sectors(range(first, first+32), 8) == 8
    per_sector = N//(32*16)*32
    k_roots = 11*(21+19+49)*per_sector
    assert k_roots == 122.375*MIB
    for size in (8, 4):
        columns = 2*(8+8)
        middle = 1+2*(8+8+size)
        roots = 8*(21+19+49)*per_sector+4*(columns+middle)*per_sector
        delta = control+k_roots-packed-roots
        print("Terminal bytes, root MiB, modeled total MiB, saving vs K MiB",
              size, roots/MIB, (packed+roots)/MIB, delta/MIB)


def transpose_check():
    """Check ownership, 32 shared banks and the paired middle's four exchanges."""
    def side(stride, forward):
        locations = {}
        width = 2 if stride == 256 else 1
        for warp in range(16):
            for i in range(0, 16, width):
                for first in range(0, 32, 32//width):
                    banks = set()
                    for lane in range(first, first+32//width):
                        thread = 32*warp+lane
                        if stride == 256:
                            row, logical = lane//16, warp*16+lane%16
                        else:
                            row, logical = divmod(thread, 256)
                        group, offset = divmod(logical, stride)
                        mask = 0
                        if forward is not None:
                            mask = 4*(group&3) if forward else 8*(group&1)
                        for k in range(width):
                            tag = (16*group+((i+k)^mask))*stride+offset
                            h, m, l = tag//256, tag//16%16, tag%16
                            slot = 4096*row+512*(h//2)+32*m+2*(l^m)+(h&1)
                            assert slot not in locations and slot%width == k
                            banks.add(slot%32)
                            locations[slot] = (4096*row+tag, thread)
                    assert len(banks) == 32
        assert sorted(locations) == list(range(8192))
        return locations

    for masked in (False, True):
        previous = None
        for src, dst in ((256, 16), (16, 1), (1, 16), (16, 256)):
            source = side(src, False if masked and src < dst else None)
            dest = side(dst, True if masked and src > dst else None)
            for slot, (tag, writer) in source.items():
                value, reader = dest[slot]
                assert tag == value
                if previous:
                    assert previous[slot][1] == writer
                if 1 in (src, dst):
                    assert writer//32 == reader//32
            previous = dest
    print("Paired middle, conflict-free shared transfers", 4*8192)


PROBE = r"""
#include <cuda_runtime.h>
#include "gfn_discovery_float_pack.h"
using namespace float_pack;

// Price just the data paths. Force an observable modification between
// load and store, retaining conversions between float and integer domains.
template<bool Packed, int Stage>
__global__ void transfer(Split src, Split dst, int* a, int* b, float* f, float* g,
                         float addend, int increment) {
    const int lane = threadIdx.x;
    constexpr bool carry = Stage == 3;
    constexpr int count = carry ? 4 : 16;
    const int paired = (lane>>4);
    const int outside = (paired&~17) | ((paired&1)<<4) | ((paired&16)>>4);
    const int first = Stage==2 ? (lane/32)*4*span+lane%32 : lane;
    const int other = position<false>(outside,lane&15);
    const int read = Stage==0 ? other : first;
    const int write = Stage==1 ? other : first;
    constexpr int stride = Stage==2 ? 16*4*span : (carry ? span : 32*16);
    #pragma unroll
    for (int i=0; i<count; ++i) {
        const int x = read+i*stride, y = write+i*stride;
        if constexpr (carry) {
            int v = Packed ? src.load(x) : a[x];
            if constexpr (Packed) dst.store(y,v+increment);
            else b[y] = v+increment;
        } else {
            float v;
            if constexpr (Packed) v = float(src.load(x));
            else if constexpr (Stage==0) v = float(a[x]);
            else v = f[x];
            v += addend;
            if constexpr (Packed) dst.store(y,int(v));
            else if constexpr (Stage==1) b[y] = int(v);
            else g[y] = v;
        }
    }
}
"""


def instruction_check():
    source = PROBE
    for stage in range(4):
        for mode in ("true", "false"):
            source += (f"template __global__ void transfer<{mode},{stage}>(Split, Split, "
                       "int*, int*, float*, float*, float, int);\n")
    results = {}
    with TemporaryDirectory() as folder:
        root = Path(folder)
        (root/"cuda_runtime.h").write_text(RUNTIME)
        for name, ops in kernels(root, source):
            stage = int(name.split("Li")[1][0])
            packed = "Lb1" in name
            count = 4 if stage == 3 else 16
            reads = sum(n for op, n in ops.items() if op.startswith("ld.global"))
            writes = sum(n for op, n in ops.items() if op.startswith("st.global"))
            assert reads == writes == count*(1+packed)
            results[stage, packed] = sum(ops.values()), reads+writes
    total = memory = 0
    for stage, label in enumerate(("forward", "inverse", "middle", "carry")):
        raw, raw_io = results[stage, False]
        split, split_io = results[stage, True]
        warps = N//32 if stage == 3 else 4*N//(32*16)
        print(label, "unpacked, packed, warp count", raw, split, warps)
        total += (split-raw)*warps
        memory += (split_io-raw_io)*warps
    assert memory == 8*4*N//32
    print("Extra transfer probe PTX visits, of which global memory", total, memory)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable layout assertions")
    starts, inv, fwd, peak = dispatch()
    verify(starts, inv, fwd)
    reject_damage(starts, inv, fwd)
    assert peak == 120 and capacity(peak) and not capacity(peak-1)
    print("Epochs, live half-fields, column jobs", EPOCHS, peak, 2*JOBS)
    root_cost(*access_check())
    transpose_check()
    instruction_check()
