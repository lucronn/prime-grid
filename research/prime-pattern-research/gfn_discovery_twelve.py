"""Cooperative 16-column / 12-carry warp boundary for the parity square."""

from collections import deque

from gfn_aligned_octet_reuse import reserve
from gfn_discovery_direct_kernel import RING, dispatch
from gfn_discovery_parity_kernel import sources as parity_sources
from gfn_discovery_shift_order import COUNT, HALVES, ROWS, TILES, half_field, words
from gfn_discovery_signed_branch import variant
from gfn_dither_device import initializer
from gfn_five_sources import _replace


EPOCHS, BLOCKS, WARPS = 143, 40, 12
STARTS = [1+t+t//10 for t in range(TILES)]
SEAM = list(range(COUNT-HALVES+1, COUNT, 2))
COLUMN_MASK = 0x00ffe0ff


def counts():
    """Issue enough inverses for the next epoch and release finished tiles."""
    inv = fwd = 0
    for e in range(EPOCHS):
        due = min(COUNT, len(SEAM)+HALVES*sum(a <= e+1 for a in STARTS))
        ready = HALVES*sum(a+1 < e for a in STARTS)
        required = 2*COUNT-BLOCKS*(EPOCHS-1-e)
        target = max(required, min(COUNT+ready, BLOCKS*(e+1)-29))
        new_inv = max(inv, due, target-ready)
        new_fwd = max(fwd, target-new_inv)
        assert new_inv <= COUNT and new_fwd <= ready
        assert new_inv-inv+new_fwd-fwd <= BLOCKS
        yield new_inv-inv, new_fwd-fwd
        inv, fwd = new_inv, new_fwd
    assert inv == fwd == COUNT


def columns(adjacent):
    ni, nf = zip(*counts(), strict=True)
    if not adjacent:
        order = SEAM + list(range(COUNT-HALVES)) + list(range(COUNT-HALVES, COUNT, 2))
        i = f = 0
        for x, y in zip(ni, nf, strict=True):
            yield order[i:i+x], list(range(f, f+y))
            i += x
            f += y
        return

    # Each tile spans two epochs. Reserve its nearest free column slots
    # on both sides, then assign the remaining slots in deadline order.
    forward, _ = reserve(nf, [a+1 for a in STARTS], False)
    inverse = [[] for _ in ni]
    inverse[0].extend(SEAM)
    backlog = deque()
    for t, start in enumerate(STARTS):
        jobs = [j for j in range(t*HALVES, (t+1)*HALVES) if j not in SEAM]
        slots = ni[start-1]-len(inverse[start-1])
        split = max(0, len(jobs)-slots)
        inverse[start-1].extend(jobs[split:])
        backlog.extend(jobs[:split])
    for jobs, count, fwd in zip(inverse, ni, forward, strict=True):
        jobs.extend(backlog.popleft() for _ in range(count-len(jobs)))
        yield sorted(jobs), fwd
    assert not backlog


def epochs(adjacent=True):
    table = []
    for e, (inv, fwd) in enumerate(columns(adjacent)):
        control = 255 << 24
        if 0 < e < EPOCHS-1:
            group, phase = divmod(e-1, 11)
            control = (10*group+phase) << 24 | (12-phase) << 8 | (phase == 10) << 12
        row = []
        for jobs, action in ((fwd, 1), (inv, 2)):
            for j in jobs:
                offset = (j//2 << 13) | (j%HALVES//2 << 4) | (j%2 << 3)
                row.append(control | offset | action)
        table.append(row+[control]*(BLOCKS-len(row)))
    return table


def carry_rows(word, block):
    """Yield the physical warp, global row and tile for each active job."""
    first = 12*block+min(block, 32)
    for warp in range(WARPS):
        high = int(warp >= (word >> 8 & 15))
        r = warp+high
        tile = (word >> 24)-high
        if r < 12+(block < 32) and tile < TILES and (high or not word & 4096):
            yield warp, first+r, tile


def verify(table):
    """Check the actual dispatch against the independent per-row due times."""
    assert len(table) == EPOCHS
    inverse, forward = {}, {}
    progress = [0]*ROWS
    owners = [None]*ROWS
    changes = peak = 0
    for e, row in enumerate(table):
        assert len(row) == BLOCKS
        touched = set()
        before = len(forward)
        for b, word in enumerate(row):
            j = half_field(word & COLUMN_MASK)
            if j is not None:
                mapping = forward if word & 3 == 1 else inverse
                assert j not in mapping
                mapping[j] = e
            for w, index, t in carry_rows(word, b):
                assert index not in touched and t == progress[index]
                r = index-12*b-min(b, 32)
                assert e == STARTS[t]+int(r >= 12-t%10)
                touched.add(index)
                progress[index] += 1
                changes += int(t > 0 and owners[index] != (b, w))
                owners[index] = b, w
        if e == 0:
            assert set(inverse) == set(SEAM).union(range(HALVES)), "bootstrap"
        peak = max(peak, len(inverse)-before)
    assert progress == [TILES]*ROWS and changes == 8920
    assert len(inverse) == len(forward) == COUNT and peak == 109
    for j in range(COUNT):
        start = STARTS[j//HALVES]
        assert inverse[j] < start and forward[j] > start+1
    return peak, changes


def controls(table):
    """Move every required initial half one epoch late and damage each carry field."""
    def reject(bad):
        try:
            verify(bad)
        except AssertionError:
            return
        raise AssertionError("accepted a damaged schedule")

    delayed = 0
    for i, word in enumerate(table[0]):
        if word & 3:
            bad = [row.copy() for row in table]
            assert not bad[1][-1] & COLUMN_MASK
            bad[0][i] &= ~COLUMN_MASK
            bad[1][-1] |= word & COLUMN_MASK
            reject(bad)
            delayed += 1
    assert delayed == 33
    for bit in (8, 12, 24):
        bad = [row.copy() for row in table]
        bad[2][1] ^= 1 << bit
        reject(bad)
    print("Rejected 33 late inverses and 3 carry dispatch faults")


def ring_header(source):
    start = source.index("RING_STEP S initial_edge")
    end = source.index("template<int A>", start)
    source = source[:start]+source[end:]
    source = _replace(source, "int first, S& edge,", "int first, int count,")
    source = _replace(source, "const int row = first+lane/2;", """
        // All lanes participate in the paired shuffle, including padding.
        const int row = first+(lane/2<count ? lane/2 : 0);""")
    source = _replace(source, "if (lane&1) {", "if ((lane&1) && lane/2<count) {")
    source = _replace(source, "barrier.sync 2, 512;", "barrier.sync 2, 384;")
    source = _replace(source, "    edge = initial_edge(state,lane);\n", "")
    source = _replace(source, "int first, int t, S& edge,", "int first, int r, int t,")
    source = _replace(source, "warp = lane/width, col", "col")
    source = _replace(source, "first+warp", "first+r")
    source = _replace(source, "base = 33*warp+", "base = 33*r+")
    return _replace(source, """    const S h = __shfl_sync(0xffffffffu,col==31 ? edge : y.h,(col+31)&31);
    edge = y.h;""", """    // The next epoch may assign this row to another warp.
    S outgoing = y.h;
    if (col==31) {
        outgoing = state.seed[r];
        state.seed[r] = y.h;
    }
    const S h = __shfl_sync(0xffffffffu,outgoing,(col+31)&31);""")


def dispatch_header(source):
    source = _replace(source, "epochs = 142;", f"epochs = {EPOCHS};")
    source = _replace(source, "block_threads = 2*threads;", "block_threads = threads+384;")
    source = _replace(source, "block_threads==1024", "block_threads==896")
    source = _replace(source, "    S edge_slope = 0;\n", "")
    start = source.index("OCTET_INLINE int carry_tile(")
    end = source.index("#if", start)
    source = source[:start]+"""OCTET_INLINE int first_row(int block) {
    return 12*block+(block<32 ? block : 32);
}

OCTET_INLINE int row_count(int block) {
    return 12+(block<32);
}

struct CarryJob { int r, t; bool active; };

OCTET_INLINE CarryJob carry_job(U word, int block, int warp) {
    const int high = warp >= int((word>>8)&15u);
    const int r = warp+high;
    const int t = int(word>>24)-high;
    return {r,t,r<row_count(block) && t<tiles && (high || !(word&4096u))};
}

"""+source[end:]
    start = source.index("            const int t = carry_tile(word);")
    end = source.index("\n        }\n    }\n}", start)
    return source[:start]+"""            CarryStorage& state = storage[1].carry;
            const int first = first_row(id);
            if (epoch==1)
                initialize<A>(work,draws,state,first,row_count(id),parity);
            const auto job = carry_job(word,id,(lane-threads)/width);
            if (job.active)
                advance<A>(work,draws,state,first,job.r,job.t,parity,next);"""+source[end:]


def sources(p=None):
    data = variant(parity_sources(p), "skipped")
    table = epochs()
    data[dispatch.TABLE] = initializer(initializer(row) for row in zip(*table, strict=True))
    data[dispatch.HEADER] = dispatch_header(data[dispatch.HEADER])
    data[RING] = ring_header(data[RING])
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable dispatch checks")
    data = sources()
    table = words(data[dispatch.TABLE], EPOCHS)
    assert table == epochs()
    print("FIFO and adjacent peak live, warp transitions", verify(epochs(False)), verify(table))
    controls(table)
