"""Count the peer notifications sufficient for a staged in-place prime-test square."""

from collections import defaultdict
from random import Random
from hashlib import sha256
from struct import pack

from gfn_discovery_shift_order import half_field, schedule, words
from gfn_family_column import REMAPPED, audit_epoch, kernel, remap
from gfn_family_peer_check import check


BLOCKS = 40
EPOCHS = 142
COUNT = BLOCKS*EPOCHS
GROUPS = range(8, BLOCKS)
HALVES = 22
TILES = 128


def dispatch():
    original = words(kernel.table())
    mapped = words(remap(kernel.table()), EPOCHS+1)
    epochs = [audit_epoch(before, after) for before, after in zip(original, mapped[:-1], strict=True)]
    carries, gaps = schedule(epochs)
    assert all(row == carries[0] for row in carries)
    assert gaps == {(1, 1): TILES}
    image = b"".join(pack("<143I36x", *row) for row in zip(*mapped, strict=True))
    assert sha256(image).hexdigest() == REMAPPED
    return mapped, epochs


def requirements(epochs):
    """Return all cross-block producers. The local predecessor is implicit."""
    inv, fwd, carry = {}, {}, {}
    for e, row in enumerate(epochs):
        for b, word in enumerate(row):
            node = e*BLOCKS+b
            index = half_field(word)
            if index is not None:
                table = inv if word & 3 == 2 else fwd
                table[divmod(index, HALVES)] = node
            if word >> 24 != 255:
                carry[word >> 24, b] = node
    assert len(inv) == len(fwd) == TILES*HALVES
    assert len(carry) == TILES*len(GROUPS)
    waits = [set() for _ in range(COUNT)]

    def link(source, target):
        assert source//BLOCKS < target//BLOCKS
        if source % BLOCKS != target % BLOCKS:
            waits[target].add(source)

    for b in GROUPS:
        for t in range(TILES):
            for h in range(HALVES):
                link(inv[t, h], carry[t, b])
                link(carry[t, b], fwd[t, h])
        for h in range(1, HALVES, 2):
            link(inv[TILES-1, h], carry[0, b])
        # Group b reads the preceding group's last row, including row zero's wrap.
        previous = GROUPS[-1] if b == GROUPS.start else b-1
        link(carry[0, b], carry[TILES-1, previous])
    return waits


def closure(waits):
    """Inclusive ancestor sets. Every synchronization must go to an older epoch."""
    reach = []
    for node, sources in enumerate(waits):
        known = reach[node-BLOCKS] if node >= BLOCKS else 0
        for source in sources:
            assert 0 <= source//BLOCKS < node//BLOCKS, "epoch order"
            assert source % BLOCKS != node % BLOCKS
            known |= reach[source]
        reach.append(known | (1 << node))
    return reach


def reduce_waits(waits, *, adjacent=False):
    """Take maximal outstanding producers, optionally advancing each to epoch e-1."""
    result, reach = [], []
    for node, sources in enumerate(waits):
        known = reach[node-BLOCKS] if node >= BLOCKS else 0
        peers = set()
        for source in sorted(sources, reverse=True):
            if known >> source & 1:
                continue
            target = (node//BLOCKS-1)*BLOCKS+source % BLOCKS if adjacent else source
            peers.add(target)
            known |= reach[target]
        result.append(peers)
        reach.append(known | (1 << node))
    return result


def masks(waits):
    return [sum(1 << (s % BLOCKS) for s in sources) for sources in waits]


def instruction_keys(waits):
    """Encode each wait with the publication of the immediately previous job."""
    publishers = set().union(*waits)
    for node, mask in enumerate(masks(waits)):
        release = (node-BLOCKS in publishers) << BLOCKS
        first = mask | release
        yield first, first | (1 << (node % BLOCKS))


def dictionary(options):
    """Minimum cover of mask pairs by matching and alternating paths."""
    graph = defaultdict(set)
    for x, y in options:
        assert (x ^ y).bit_count() == 1
        even, odd = (x, y) if x.bit_count() % 2 == 0 else (y, x)
        graph[even].add(odd)
    match = {}

    def augment(left, seen):
        if left in seen:
            return False
        seen.add(left)
        for right in sorted(graph[left]):
            if right not in match or augment(match[right], seen):
                match[right] = left
                return True
        return False

    for left in sorted(graph):
        augment(left, set())
    assert len(set(match.values())) == len(match)
    assert all(right in graph[left] for right, left in match.items())
    reached = set(graph) - set(match.values())
    stack = list(reached)
    right_side = set()
    while stack:
        for right in graph[stack.pop()]:
            right_side.add(right)
            left = match[right]
            if left not in reached:
                reached.add(left)
                stack.append(left)
    cover = (set(graph)-reached) | right_side
    assert len(cover) == len(match) and all(x in cover or y in cover for x, y in options)
    return sorted(cover)


def encode(mapped, waits):
    options = list(instruction_keys(waits))
    book = dictionary(options)
    assert len(book) <= 32
    blocks = [list(row)+[0]*9 for row in zip(*mapped, strict=True)]
    for node, (x, y) in enumerate(options):
        epoch, block = divmod(node, BLOCKS)
        code = book.index(x if x in book else y)
        assert not blocks[block][epoch] & 0x1f00
        blocks[block][epoch] |= code << 8
    for slot, key in enumerate(book):
        # Warp zero watches blocks 8..39, warp one watches blocks 0..7.
        high = (key >> 8) & 0xffffffff
        low = (key & 255) | ((key >> BLOCKS) << 8)
        blocks[slot][144:146] = [high, low]
    image = b"".join(pack("<152I", *row) for row in blocks)
    assert len(image) == 24320
    print("Dictionary, bytes, packed SHA256", len(book), len(image), sha256(image).hexdigest())
    return blocks


def decode(blocks, mapped):
    """Use the device's two lane groups and the epoch before the current one."""
    waits, publications = [], set()
    for e, row in enumerate(mapped[:-1]):
        for b, original in enumerate(row):
            word = blocks[b][e]
            assert word & ~0x1f00 == original
            assert blocks[b][EPOCHS] == mapped[-1][b]
            hi, lo = blocks[(word >> 8) & 31][144:146]
            assert lo < 512 and (e or hi == lo == 0)
            start = (e-1)*BLOCKS
            sources = set()
            for peer in range(BLOCKS):
                mask, lane = (lo, peer) if peer < 8 else (hi, peer-8)
                if peer != b and mask >> lane & 1:
                    sources.add(start+peer)
            waits.append(sources)
            if lo & 256:
                publications.add(start+b)
    assert publications == set().union(*waits), "publication coverage"
    return waits


def summary(name, waits, floor):
    reach = closure(waits)
    assert all(path & need == need for path, need in zip(reach, floor, strict=True)), "missing order"
    edges = sum(map(len, waits))
    active = sum(bool(row) for row in waits)
    publications = len(set().union(*waits))
    excess = sum((path ^ need).bit_count() for path, need in zip(reach, floor, strict=True))
    masks_by_node = masks(waits)
    assert all(word.bit_count() == len(row) for word, row in zip(masks_by_node, waits, strict=True))
    warp_count = sum(bool(w >> 8) + bool(w & 255) for w in masks_by_node)
    sectors = sum(bool((w >> i) & 255) for w in masks_by_node for i in range(0, BLOCKS, 8))
    print(name, "edges, active, publications, warps, sectors, extra pairs",
          edges, active, publications, warp_count, sectors, excess)
    return reach


def plans():
    mapped, epochs = dispatch()
    raw = requirements(epochs)
    direct = []
    full = []
    for node, sources in enumerate(raw):
        latest = {}
        for source in sorted(sources):
            latest[source % BLOCKS] = source
        direct.append(set(latest.values()))
        start = node-node % BLOCKS
        full.append(set(range(start-BLOCKS, start))-{node-BLOCKS} if start else set())
    exact = reduce_waits(direct)
    adjacent = reduce_waits(direct, adjacent=True)
    floor = closure(raw)
    print("Raw cross-block edges", sum(map(len, raw)))
    for name, waits in (("grid", full), ("direct", direct), ("exact", exact), ("adjacent", adjacent)):
        reach = summary(name, waits, floor)
        if name in ("direct", "exact"):
            assert reach == floor
    assert all(node//BLOCKS == source//BLOCKS+1
               for node, peers in enumerate(adjacent) for source in peers)
    blocks = encode(mapped, adjacent)
    restored = decode(blocks, mapped)
    assert restored == adjacent
    for name, waits in (("exact", exact), ("decoded", restored)):
        print(name, "checked regions, seed words", *check(mapped, waits))
    return mapped, epochs, exact, restored, blocks


def simulate(waits, *, stale=False, equality=False):
    """Execute one job at a time with overshoot allowed and data ready only on completion."""
    rng = Random(20261224414)
    published = [EPOCHS if stale else 0]*BLOCKS
    finished = [0]*BLOCKS
    releases = set().union(*waits)
    overshoots = 0
    for _ in range(COUNT):
        ready = []
        for b, epoch in enumerate(finished):
            if epoch == EPOCHS:
                continue
            peers = waits[epoch*BLOCKS+b]
            if all(published[s % BLOCKS] >= epoch for s in peers):
                if not equality or all(published[s % BLOCKS] == epoch for s in peers):
                    ready.append(b)
        assert ready, "deadlock"
        b = rng.choice(ready)
        node = finished[b]*BLOCKS+b
        for source in waits[node]:
            other = source % BLOCKS
            assert finished[other] >= finished[b], "stale"
            overshoots += published[other] > finished[b]
        finished[b] += 1
        if node in releases:
            published[b] = finished[b]
    assert min(finished) == EPOCHS
    return overshoots


def controls(mapped, waits):
    # In each mutation remove one ray from the first or second carry.
    for bootstrap in (True, False):
        tile = 0 if bootstrap else 1
        target = (tile+1)*BLOCKS+8
        assert mapped[tile+1][8] >> 24 == tile
        source = next(s for s in sorted(waits[target])
                      if half_field(mapped[tile][s % BLOCKS] & ~4)//HALVES == (127 if bootstrap else 1))
        bad = [row.copy() for row in waits]
        bad[target].remove(source)
        if not bootstrap:
            bad[target].add(source-BLOCKS)
        try:
            check(mapped, bad)
        except AssertionError as error:
            assert error.args == ((source, target),)
        else:
            raise AssertionError("accepted a missing producer")

    overshoots = simulate(waits)
    assert overshoots > 0
    for mode, reason in (("stale", "stale"), ("equality", "deadlock")):
        try:
            simulate(waits, **{mode: True})
        except AssertionError as error:
            assert str(error) == reason
        else:
            raise AssertionError("accepted an invalid generation policy")
    print("Overshoots, rejected order and counter mutations", overshoots, 4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    mapped, _, _, waits, _ = plans()
    controls(mapped, waits)
