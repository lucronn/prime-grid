"""Symbolic shared-memory replay for the two ordered 2,400-key graphs.

Slots hold exact pre-power labels. Each raw triple occupies three words and
each transformed operand occupies three low words and a separate high word.
Synthetic tags exercise the table without querying any candidate outcomes.
"""

from contextlib import redirect_stdout
from fractions import Fraction
from math import ceil

from gfn_discovery_sieve_joint import search, staged
from gfn_discovery_sieve_joint_check import descent, layout, upper_tree


SIDE, BUCKETS, THREADS = 2400, 2048, 416
END = (1 << 12)-1
HEAD = SIDE
SCRATCH = HEAD+BUCKETS
BITMAP = HEAD+BUCKETS//2
# The bitmap ends at scratch word 1023. Rebase on the next triple boundary.
RIGHT = SCRATCH+3*ceil((BITMAP+BUCKETS-SCRATCH)/3)
LEFT_HIGH = SCRATCH+3*1030
RIGHT_HIGH = RIGHT+3*805
WORDS = max(LEFT_HIGH+243, RIGHT_HIGH+256)


def label(v, reverse):
    """A negative right label includes the single denominator factor of 16."""
    return Fraction(1, -16*v if v < 0 else v) if reverse else v


def tree(graphs, front, dead):
    """Check each block epoch, then the two independently descending warps."""
    left, right = graphs
    _, slots = layout(left, dead)
    state, common, initial = upper_tree(graphs, front, slots)
    live = {slots[v] for v in left[0]} | set(initial.values()) | set(range(775, 783))
    assert len(live) == 314
    # Ascend U1, U2 and the upper warp. Keep U3/U4/D1 in registers.
    # The same lane squares inverse two twice, updating slot 783 in place.
    extra_reads = [
        {slots[v] for v in common} | {724},
        set(range(787, 915)) | {783},
        set(range(915, 979)) | set(range(775, 783)) | {783, 787+44, slots[common[88]]},
    ]
    extra_writes = [
        set(range(787, 915)) | {783},
        set(range(915, 979)) | {783},
        set(range(979, 1011)) | {784, 785, 786},
    ]
    for level, reads, writes in zip(front, extra_reads, extra_writes, strict=True):
        reads.update(slots[v] for pair in level for v in pair)
        outputs = {slots[a*b] for a, b in level}
        assert reads <= live and len(outputs) == len(level)
        assert outputs.isdisjoint(live | writes)
        assert (writes & live) == ({783} if 783 in reads and 783 in writes else set())
        live.update(outputs | writes)  # Block barrier before the next level.
    assert live == {i for i, value in enumerate(state) if value is not None}

    # Publish the final six scaled copies beyond the old 1,024 triples.
    # This keeps every original left operand alive in its original order.
    marks = sorted(v for v in right[0] if v < 0 and -v in right[0])
    destinations = [*range(775, 783), 784, 785, 786, *range(1024, 1030)]
    baseline = None
    for order in ((0, 1), (1, 0)):
        cache = state+[None]*6
        inverse = initial.copy()
        reads, writes = [set(), set()], [set(), set()]
        for warp in order:
            reads[warp].update(slots[p] for p in common[128*warp:128*(warp+1)])
            for branch in range(32*warp, 32*warp+32):
                reads[warp].update((915+(branch ^ 1), 787+2*branch, 788+2*branch,
                                    979+branch//2))
            if warp == 0:
                reads[0].update((784, 785, 786))
            assert reads[warp] <= live
            before = set(inverse.values())
            # descent loads all siblings and parents before the warp stores.
            descent(warp, cache, common, inverse)
            writes[warp] = set(inverse.values())-before
            if warp == 0:
                # Warp barrier after publication, then read the positive leaves.
                sources = {inverse[-v] for v in marks}
                assert sources <= writes[0] | {724}
                assert set(destinations).isdisjoint(sources | writes[0] | {783})
                reads[0].update(sources | {783})
                for v, dst in zip(marks, destinations, strict=True):
                    cache[dst] = cache[inverse[-v]]*cache[783]
                    inverse[v] = dst
                writes[0].update(destinations)
        assert writes[0].isdisjoint(reads[1] | writes[1])
        assert writes[1].isdisjoint(reads[0])
        assert set(inverse) == set(right[0]) and len(set(inverse.values())) == 322
        assert all(cache[i] == label(v, True) for v, i in inverse.items())
        assert all(cache[slots[v]] == v for pair in left[2] for v in pair)
        if baseline is None:
            baseline = cache, inverse
        assert (cache, inverse) == baseline
    return slots, cache, inverse


def terminals(memory, base, high, slots, pairs, values, reverse):
    """Transform the first operands in place after the graph's last barrier."""
    assert len(set(slots.values())) == len(slots)
    assert 0 <= min(slots.values()) <= max(slots.values()) < 1024
    first, second = map(set, zip(*pairs, strict=True))
    assert (len(first), len(second)) == ((256, 488) if reverse else (243, 450))
    assert first & second == (set() if reverse else {488, 490, 491, 493, 494, 497})
    # A dual-use label keeps its original raw triple. Put its transformed
    # copy in a retired slot from this graph after all tree consumers finish.
    free = iter(sorted(slots[v] for v in slots.keys()-first-second))
    jobs, codes = [], {}
    for rank, v in enumerate(sorted(first)):
        src = base+3*slots[v]
        dst = next(free) if v in second else slots[v]
        assert base+3*dst+2 < high and high+rank < len(memory)
        raw = memory[src:src+3]
        assert raw == [label(v, reverse)]*3
        jobs.append((base+3*dst, high+rank, ("transformed", raw[0])))
        codes[v] = (dst, rank)
    assert len({dst for dst, _, _ in jobs}) == len(jobs)
    assert {dst for dst, _, _ in jobs}.isdisjoint(base+3*slots[v] for v in second)
    for dst, upper, token in jobs:
        memory[dst:dst+3] = [token]*3
        memory[upper] = token
    # Block barrier. The original rank is implicit in the descriptor index.
    assert len(pairs) == len(values) == SIDE
    for (a, b), value in zip(pairs, values, strict=True):
        dst, rank = codes[a]
        code = dst | (slots[b] << 10) | (rank << 20)
        assert code < (1 << 28)
        u = base+3*(code & 1023)
        x = base+3*((code >> 10) & 1023)
        token = memory[high+(code >> 20)]
        assert memory[u:u+3] == [token]*3 and token == ("transformed", label(a, reverse))
        assert memory[x:x+3] == [label(b, reverse)]*3
        expected = Fraction(1, 16*value) if reverse else value
        assert token[1]*memory[x] == expected


def compact(memory, tags):
    """Insert into full-width heads, then compact and rebuild the bitmap."""
    memory[HEAD:SCRATCH] = [END]*BUCKETS
    expected = [0]*BUCKETS
    for i, tag in enumerate(tags):
        bucket = tag >> 21
        prior = memory[HEAD+bucket]
        memory[HEAD+bucket] = i
        memory[i] = ((tag >> 1) & 0xfffff) << 12 | prior
        expected[bucket] |= 1 << ((tag >> 16) & 31)
    # Block barrier after link publication. Each thread loads up to three
    # packed words before any thread can overwrite a full-width head.
    pending = []
    for lane in range(THREADS):
        for i in range(lane, BUCKETS//2, THREADS):
            lo, hi = memory[HEAD+2*i:HEAD+2*i+2]
            pending.append((HEAD+i, lo | (hi << 16)))
    assert len(pending) == BUCKETS//2 and ceil(len(pending)/THREADS) == 3
    for dst, word in pending:  # Block barrier between loads and stores.
        memory[dst] = word
    # Block barrier. One owner per bucket, including every empty chain.
    seen = set()
    for bucket in range(BUCKETS):
        packed = memory[HEAD+bucket//2]
        i = (packed >> (16*(bucket % 2))) & END
        bits = 0
        while i != END:
            assert i < SIDE and i not in seen and tags[i] >> 21 == bucket
            seen.add(i)
            link = memory[i]
            even = (bucket << 21) | ((link >> 12) << 1)
            assert even == (tags[i] & ~1)
            bits |= 1 << (link >> 27)
            i = link & END
        memory[BITMAP+bucket] = bits
    assert len(seen) == SIDE and memory[BITMAP:BITMAP+BUCKETS] == expected


def audit(axes, graphs, front, back, dead):
    left, right = graphs
    slots, cache, inverse = tree(graphs, front, dead)
    memory = [None]*WORDS
    for i, value in enumerate(cache):
        memory[SCRATCH+3*i:SCRATCH+3*i+3] = [value]*3
    terminals(memory, SCRATCH, LEFT_HIGH, slots, left[2], axes[0][0], False)
    # Exercise mixed collisions and a worst-case single chain at the last bucket.
    compact(memory.copy(), [(2047 << 21) | i for i in range(SIDE)])
    compact(memory, [(i*0x9e3779b9) & 0xffffffff for i in range(SIDE)])
    table = memory[:BITMAP+BUCKETS]
    assert len(table) <= RIGHT

    # Rebase without copying the 322 retained right seeds. Slots 0..356
    # and 688..804 are free, with no zero sentinel for these binary pairs.
    shift = (RIGHT-SCRATCH)//3
    slots = {v: i-shift for v, i in inverse.items()}
    assert min(slots.values()) == 357 and max(slots.values()) == 687
    for v, i in slots.items():
        src = RIGHT+3*i
        assert memory[src:src+3] == [label(v, True)]*3
    available = iter([*range(357), *range(688, 805)])
    for level in back:
        updates = {}
        for a, b in level:
            i, j = RIGHT+3*slots[a], RIGHT+3*slots[b]
            updates[a*b] = memory[i]*memory[j]
        assert len(updates) == len(level) and slots.keys().isdisjoint(updates)
        for v, value in updates.items():
            slot = next(available)
            assert slot not in slots.values()
            slots[v] = slot
            dst = RIGHT+3*slot
            memory[dst:dst+3] = [value]*3
        # Block barrier before any reads of newly published nodes.
    assert next(available, None) is None and len(slots) == 796
    terminals(memory, RIGHT, RIGHT_HIGH, slots, right[2], axes[1][0], True)
    assert memory[:len(table)] == table and len(memory) == WORDS
    assert 4*WORDS == 32580 < 32*1024
    print("Seed ladders, original ordered pairs, transformed operands", 314, 2*SIDE, 243+256)
    print("Left and right scratch words", LEFT_HIGH+243-SCRATCH, RIGHT_HIGH+256-RIGHT)
    print("Shared bytes, spare bytes", 4*WORDS, 32*1024-4*WORDS)
    return 4*WORDS


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable layout checks")
    with redirect_stdout(None):
        axes, graphs = search()
        front, back, dead = staged(graphs)
    audit(axes, graphs, front, back, dead)
