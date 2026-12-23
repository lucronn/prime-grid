"""Local barriers between independent iterations of the staged 142-round square.

schedule(mode) returns a C++ table initializer like gfn_family_column.remap.
At every zero-based epoch in internal_boundaries(mode) use __syncthreads()
in place of grid.sync() before reading the next dispatch word. All 1,024
threads participate. Other boundaries retain their cooperative grid barrier.
"""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from struct import pack

from gfn_aligned_octet_reuse import lru, trace_for
import gfn_discovery_shift_order as order
from gfn_dither_device import initializer
from gfn_family_column_slots import SELECT, SLOTS, assign, parity


# (iterations, tiles carried, inverse columns, forward columns). A group
# consumes only earlier groups' columns and publishes to later groups.
# Each repeated section advances 10 tiles in 11 iterations.
START = ((1, 0, 33, 0), (1, 1, 38, 0))
END = ((1, 1, 0, 40), (1, 1, 11, 12), (1, 1, 0, 36), (1, 0, 0, 22))
RUN49 = (
    (1, 1, 28, 12), (2, 2, 48, 32), (2, 2, 40, 40), (2, 2, 32, 48),
    (1, 1, 12, 28), (1, 1, 22, 18), (2, 1, 38, 42),
)
RUN61 = (
    (2, 2, 52, 28), (2, 2, 36, 44), (2, 2, 44, 36), (2, 2, 28, 52),
    (1, 1, 16, 24), (2, 1, 44, 36),
)
PLANS = {
    49: START + RUN49*12 + ((1, 1, 18, 22), (1, 1, 32, 8), (2, 2, 44, 36)) + END,
    61: START + RUN49[:5] + ((2, 1, 42, 38), (1, 1, 24, 16)) + RUN61*11 + RUN61[:2] + END,
}
SLOTS_BY_MODE = {
    49: SLOTS,
    61: [(block % 11, (block+2) % 11) for block in range(40)],
}
DIGESTS = {
    49: "2a12b6a6d70be82de101490eac01f1abc5f66eec854e29ce57a24a82f4792bf6",
    61: "07a7c1ea5fb6252012c0f55888e89181d5bd7d74639407ac3dcf8e5ca19e5063",
}


def internal_boundaries(mode=49):
    """Epochs at which the preceding iteration requires only a block barrier."""
    epoch = 0
    local = []
    for length, carries, _, _ in PLANS[mode]:
        assert length in (1, 2) and 0 <= carries <= length
        if length == 2:
            local.append(epoch+1)
        epoch += length
    assert epoch == 142 and len(local) == mode
    return tuple(local)


def place(jobs, slots):
    """Use the staged-bank matching rule, allowing either direction per block."""
    placed = [0]*40

    def augment(job, seen):
        field = (job >> 4) & 15
        for block, choices in enumerate(slots):
            if block in seen or field not in choices:
                continue
            seen.add(block)
            if not placed[block] or augment(placed[block], seen):
                placed[block] = (job & ~SELECT) | (choices.index(field) << 2)
                return True
        return False

    for job in jobs:
        if not augment(job, set()):
            raise ValueError("no staged root assignment")
    return placed


def dispatch(mode=49):
    """Carry the first r tiles of a group in order. Issue forwards first."""
    columns = [
        ((tile*11+field) << 13) | (field << 4) | (half << 3)
        for tile in range(128) for half in range(2) for field in range(11)
    ]
    # The eleven odd halves of the final tile supply both wrap predecessors.
    inverse = iter(w | 2 for w in columns[-11:]+columns[:-11])
    forward = iter(w | 1 for w in columns)
    rows = []
    tile = 0
    for length, carries, ni, nf in PLANS[mode]:
        jobs = [next(forward) for _ in range(nf)] + [next(inverse) for _ in range(ni)]
        assert 40*(length-1) < len(jobs) <= 40*length
        for offset in range(length):
            row = place(jobs[40*offset:40*(offset+1)], SLOTS_BY_MODE[mode])
            for block in range(40):
                active = block >= 8 and offset < carries
                row[block] |= (tile+offset if active else 255) << 24
            rows.append(row)
        tile += carries
    assert tile == 128 and next(inverse, None) is next(forward, None) is None
    return rows


def group_audit(clean, local):
    """Check each producer and consumer with arbitrary progress between CTAs."""
    carries, _ = order.schedule(clean)
    assert all(group == carries[0] for group in carries)
    order.transfer(carries[0])
    starts = [e for e in range(len(clean)) if e not in local] + [len(clean)]
    assert starts[0] == 0
    consumed = live = peak = coarse = 0
    for first, stop in zip(starts, starts[1:]):
        group = clean[first:stop]
        tiles = [row[-1] >> 24 for row in group if row[-1] >> 24 != 255]
        count = len(tiles)
        assert tiles == list(range(consumed, consumed+count))
        # At any cut the completed lower iterations on a block form a prefix.
        # Charge an inverse at entry and release a forward only at its end.
        simultaneous = live
        opened = closed = 0
        for block in zip(*group, strict=True):
            change = high = 0
            for word in block:
                job = order.half_field(word)
                if job is None:
                    continue
                tile = job // order.HALVES
                if word & 3 == 2:
                    assert tile >= consumed+count, "unpublished inverse"
                    if tile == 127 and job & 1:
                        assert consumed+count == 0, "unpublished seed"
                    opened += 1
                    change += 1
                else:
                    assert tile < consumed, "unpublished carry"
                    closed += 1
                    change -= 1
                high = max(high, change)
            simultaneous += high
        # Bootstrap reads the preceding row's last tile before its overwrite.
        assert consumed or count < 128, "seed overwritten"
        peak = max(peak, simultaneous)
        coarse = max(coarse, live+opened)
        live += opened-closed
        consumed += count
    assert consumed == 128 and live == 0
    return peak, coarse


def delays(rows, local):
    """Check every unpaired boundary has at least one adjacent dependency."""
    carries = {}
    for epoch, row in enumerate(rows):
        tile = row[-1] >> 24
        if tile != 255:
            carries[tile] = epoch
    gaps = Counter()
    required = set()
    for epoch, row in enumerate(rows):
        for word in row:
            job = order.half_field(word & ~SELECT)
            if job is None:
                continue
            carry = carries[job // order.HALVES]
            gap = carry-epoch if word & 3 == 2 else epoch-carry
            assert gap > 0
            gaps[gap] += 1
            if gap == 1:
                required.add(max(carry, epoch))
    assert required == set(range(1, 142)) - set(local)
    assert gaps.total() == 5632
    return gaps.total()-gaps[1]


def verify(rows, mode):
    """Check emitted addresses, selectors, global publication and wrap order."""
    slots = SLOTS_BY_MODE[mode]
    assert len(rows) == 142
    for row in rows:
        for word, choices in zip(row, slots, strict=True):
            job = order.half_field(word & ~SELECT)
            bank = (word >> 2) & 1
            if job is None:
                assert bank == 0, "idle selector"
            else:
                assert bank < len(choices) and choices[bank] == (job//2) % 11, "wrong bank"
    actions = Counter(w & 3 for row in rows for w in row)
    assert actions == {0: 48, 1: 2816, 2: 2816}
    clean = [[w & ~SELECT for w in row] for row in rows]
    local = internal_boundaries(mode)
    peaks = group_audit(clean, local)
    assert peaks == ({49: 103, 61: 107}[mode], 143)
    # For a pair with two carries, the earlier one cannot forward in the
    # next iteration and the later one cannot invert in the previous one.
    # For a pair with one carry, one of these constraints applies.
    floor = 22*sum(count for length, count, _, _ in PLANS[mode] if length == 2)
    assert floor <= delays(rows, local) == {49: 3055, 61: 3517}[mode]
    return peaks


@lru_cache(maxsize=2)
def schedule(mode=49):
    """Return the 40 × 152 dispatch table with two four-bit field tags."""
    rows = dispatch(mode)
    verify(rows, mode)
    tags = [s[0] | ((s[1] if len(s) == 2 else 15) << 4) for s in SLOTS_BY_MODE[mode]]
    blocks = list(zip(*rows, tags, strict=True))
    image = b"".join(pack("<143I36x", *block) for block in blocks)
    assert len(image) == 24_320 and sha256(image).hexdigest() == DIGESTS[mode]
    return initializer(initializer(block) for block in blocks)


def traffic(rows):
    """One lockstep ordering. Price in-place data and draws, excluding parity."""
    # The initial placeholder puts bootstrap at index two in the LRU replay.
    trace = [([], [], [])]
    for row in rows:
        tile = row[-1] >> 24
        jobs = [(w & 3, order.half_field(w & ~SELECT)) for w in row]
        trace.append(([j for action, j in jobs if action == 2],
                      list(range(22*tile, 22*tile+22)) if tile != 255 else [],
                      [j for action, j in jobs if action == 1]))
    prices = []
    for striped in (False, True):
        visits = trace_for(trace, striped)
        for capacity in sorted(lru.CAPACITIES):
            assert lru.compressed(visits, 4, capacity) == lru.literal(visits, 4, capacity)
            prices.append(sum(lru.compressed(visits, lru.ROWS, capacity)))
    return prices


def study():
    original = [assign(row) for row in order.words(parity.kernel.table())]
    assert delays(original, ()) == 467
    baseline = traffic(original)
    print("Control sectors, phase then striped at 3, 3.5, 4 MiB", baseline)
    for mode in PLANS:
        rows = dispatch(mode)
        schedule(mode)
        local = internal_boundaries(mode)
        print("Local, grid, staged banks, live and coarse peaks", mode, 141-mode,
              sum(map(len, SLOTS_BY_MODE[mode])), *verify(rows, mode))
        print("Initializer SHA-256 over padded little-endian words", DIGESTS[mode])
        print("Internal boundaries", local)
        print("Edges spanning at least two iterations, control and trial", 467, delays(rows, local))
        print("Extra traffic in us at 320 GB/s",
              [(a-b)/10000 for a, b in zip(traffic(rows), baseline, strict=True)])
        clean = [[w & ~SELECT for w in row] for row in rows]
        order.rejected(lambda: group_audit(clean, (1, *local)), "unpublished inverse")
        rows[0][0] ^= SELECT
        reason = "wrong bank" if rows[0][0] & 3 else "idle selector"
        order.rejected(lambda: verify(rows, mode), reason)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule and ordering checks")
    study()
