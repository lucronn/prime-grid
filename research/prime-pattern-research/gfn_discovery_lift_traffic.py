"""Trace 32-byte sectors for the physical paired-XOR predictor."""

from collections import OrderedDict

import numpy as np

from gfn_discovery_lift_blocks_price import FULL, prior
from gfn_discovery_lift_radix import roots4
from gfn_discovery_lift_radix_cost import thresholds


M = 1 << 20
BLOCKS = 256
THREADS = 128
WARPS = BLOCKS*THREADS//32
MIB = 1 << 20
TERMINAL = M//4
PACKED = TERMINAL//8
REGULAR = (TERMINAL-1)//3
SCALED = -1
LAST = 9


def offset(level):
    return (4**level-1)//3


def plane(level, prefix):
    """Four-float slots. Terminal first, descending levels, scaled root last."""
    if level == LAST:
        return prefix//8
    if level == SCALED:
        return PACKED+REGULAR+prefix
    start = PACKED + (TERMINAL-4**(level+1))//3
    split = {3: 4, 7: 4, 8: 2}.get(level, 1)
    return start + (prefix % split)*(4**level//split) + prefix//split


def verify_records():
    ordinary, shears, last = roots4(M)
    scaled = ordinary[:4]*np.float32(2.0**-45/TERMINAL)
    turns = last.reshape(-1, 4, 2)
    table = np.empty((PACKED+REGULAR+1, 4), dtype=np.float32)
    table[:PACKED] = turns[:, 0, :].reshape(-1, 4)
    table[-1] = scaled
    assigned = np.zeros(len(table), dtype=bool)
    assigned[:PACKED] = assigned[-1] = True
    for level in range(LAST):
        slots = plane(level, np.arange(4**level))
        assert len(np.unique(slots)) == len(slots) and not assigned[slots].any()
        assigned[slots] = True
        table[slots] = shears.reshape(-1, 4)[offset(level):offset(level+1)]
    assert assigned.all()
    for level in range(LAST):
        slots = plane(level, np.arange(4**level))
        original = shears.reshape(-1, 4)[offset(level):offset(level+1)]
        assert np.array_equal(table[slots].view("u4"), original.view("u4"))
    assert np.array_equal(table[plane(SCALED, 0)].view("u4"), scaled.view("u4"))
    pairs = table[:PACKED].reshape(-1, 2)
    x, y = pairs.T
    reconstructed = np.column_stack((x, y, -y, x, -x, -y, y, -x))
    assert np.array_equal(reconstructed.view("u4").ravel(), last.view("u4"))
    print("Terminal pairs", len(last)//2, "canonical and compact live bytes",
          (REGULAR+1)*16+last.nbytes, table.nbytes)
    roots4.cache_clear()


def group(level, prefix):
    return [(level, prefix)] + [(level+1, 4*prefix+j) for j in range(4)]


def requests(kernel, compact):
    lane = np.arange(BLOCKS*THREADS, dtype=np.int32)
    u = (lane % THREADS)//8
    if kernel != "middle":
        steps = group(0, 0*lane) + group(2, u)
        if kernel == "inverse":
            steps[0] = SCALED, 0*lane
            steps.reverse()
        return steps
    row = lane//THREADS
    parent = 16*row + u
    outer = group(4, row) + group(6, parent)
    pair = 16*parent + 2*(lane % 8)
    assert np.array_equal(pair, 2*lane)
    first = [(8, pair), (8, pair+1)]
    terminal = [(LAST, 4*pair)]
    if not compact:
        terminal = [(LAST, 4*pair+j) for j in range(8)]
    return outer + first + terminal + first[::-1] + outer[::-1]


def sectors(kernel, compact):
    """One row per issued instruction, one column per thread."""
    trace = []
    lane_bytes = 0
    coverage = {}
    for level, prefix in requests(kernel, compact):
        if compact:
            address = 16*plane(level, prefix)
            size = 16
        elif level == LAST:
            address = 16*MIB + 8*prefix
            size = 8
        elif level == SCALED:
            address = 32*MIB + 16*prefix
            size = 16
        else:
            address = 16*(offset(level) + prefix)
            size = 16
        if compact and level == LAST:
            assert np.all(prefix % 8 == 0)
            prefix = prefix//8
            count = PACKED
        else:
            count = 4**max(level, 0)
        if level not in coverage:
            coverage[level] = np.zeros(count, dtype=bool)
        coverage[level][prefix] = True
        assert np.all(address % size == 0)
        trace.append(address//32)
        lane_bytes += len(prefix)*size
    assert all(entries.all() for entries in coverage.values())
    return np.stack(trace), lane_bytes


def warp_count(trace):
    warps = trace.reshape(-1, 32)
    assert (warps[:, 1:] >= warps[:, :-1]).all()
    return len(warps) + np.count_nonzero(warps[:, 1:] != warps[:, :-1])


def paired_cache(trace):
    """Two CTAs sharing a cold, fully associative root-only LRU partition."""
    # All even row pairs have the same intra-pair equality pattern.
    blocks = trace.reshape(len(trace), BLOCKS, 4, 32)
    sample = blocks[:, :2].reshape(-1, 32)
    _, codes = np.unique(sample, return_inverse=True)
    for start in range(2, BLOCKS, 2):
        other = blocks[:, start:start+2].reshape(-1, 32)
        assert np.array_equal(np.unique(other, return_inverse=True)[1], codes)
    sequence = []
    for warp in sample.tolist():
        sequence.extend(dict.fromkeys(warp))
    fills = {}
    for kib in (4, 8, 16, 32):
        cache = OrderedDict()
        misses = 0
        for sector in sequence:
            if sector in cache:
                cache.move_to_end(sector)
                continue
            misses += 1
            cache[sector] = None
            if len(cache) > kib*1024//32:
                cache.popitem(last=False)
        fills[kib] = misses*(BLOCKS//2)
    return fills


def root_counts(compact):
    totals = np.zeros(4, dtype=np.int64)
    union = set()
    for kernel in ("forward", "middle", "inverse"):
        trace, lane_bytes = sectors(kernel, compact)
        rows = trace.reshape(len(trace), BLOCKS, THREADS).transpose(1, 0, 2)
        blocks = np.sort(rows.reshape(BLOCKS, -1), axis=1)
        per_block = 1 + np.count_nonzero(blocks[:, 1:] != blocks[:, :-1], axis=1)
        assert per_block.min() == per_block.max()
        distinct = np.unique(trace)
        union.update(distinct.tolist())
        counts = (lane_bytes, warp_count(trace), per_block.sum(), len(distinct))
        print("compact" if compact else "canonical", kernel, "instructions", len(trace),
              "bytes, sectors warp/block/kernel", tuple(map(int, counts)))
        totals += counts
        if kernel == "middle":
            print("Paired CTA root LRU misses", paired_cache(trace))
    totals[3] = len(union)
    print("Root MiB", totals * [1, 32, 32, 32] / MIB)
    assert totals[0] == (45*16 if compact else 44*16+8*8)*WARPS*32
    return totals[1:]*32/MIB


def array_counts():
    lane = np.arange(THREADS)
    digit = np.arange(16)[:, None]
    row = 16*digit + lane//8
    start = row*4096
    for name, positions, width in (
        ("adjacent", [2*(lane % 8)+bit for bit in (0, 1)], 1),
        ("half-strip", [lane % 8+8*bit for bit in (0, 1)], 1),
        ("int2", [2*(lane % 8)], 2),
    ):
        scalar = [start + pos for pos in positions]
        wanted = (np.arange(256)[:, None]*4096 + np.arange(16)).ravel()
        for base in scalar:
            assert np.all(base % width == 0)
        covered = np.concatenate([base.ravel()+k for base in scalar for k in range(width)])
        assert np.array_equal(np.sort(covered), wanted)
        # Two separate real halves and two endpoints.
        count = sum(warp_count(base//8) for base in scalar)*BLOCKS*4
        print(name, "two endpoint sector MiB", count*32/MIB)
        assert count*32 == (32 if name == "adjacent" else 16)*MIB
    # Each of these vector patterns occurs twice. Words are packed in pairs.
    column = (16*(lane//8)+digit)*2048 + lane % 8
    middle = 128*digit + lane
    assert np.array_equal(np.sort(middle.ravel()), np.arange(2048))
    assert np.array_equal(np.sort(column.ravel()),
                          (np.arange(256)[:, None]*2048+np.arange(8)).ravel())
    for indices in (column, middle):
        assert warp_count(indices//2)*BLOCKS*32 == 8*MIB
    print("Internal global MiB", 4*8, "shared MiB", 12*8)


def budgets():
    folded = thresholds()[0]
    milliseconds = folded*65536/FULL*float(prior.RATE)
    peak = 320e6*milliseconds/MIB
    print("Budget ms and MiB", milliseconds, peak)
    for compact in (False, True):
        roots = root_counts(compact)
        for arrays in (80, 64):
            total = arrays + roots
            print("Arrays", arrays, "MiB totals", total,
                  "required GB/s", total*MIB/(milliseconds*1e6),
                  "remaining MiB", peak-total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify_records()
    array_counts()
    budgets()
