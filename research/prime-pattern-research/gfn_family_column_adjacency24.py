"""Column delay floors and schedules with 135 or seven global barriers."""

from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, combinations, product
from json import dumps
from math import ceil
from pathlib import Path
from struct import pack

import gfn_family_column_waves as waves
from gfn_family_column_slots import SLOTS, SELECT, assign, parity
from gfn_discovery_shift_order import half_field, rejected, words


def lower_bound(omitted):
    """Four necessary inequalities for the 142-epoch square."""
    return max(463, 415+8*omitted, 76+36*omitted, 44*omitted-528)


def delay_floor(epochs, tiles):
    """Maximize eligible immediate work, relaxing every delayed-job placement.

    The state records carries through the current epoch, its carry flag, the
    previous carry flag delivered over a grid boundary, and omitted cuts.
    At the first and last carries we can assume the outermost useful cuts
    sit directly against the carry. Sliding a required barrier through the
    adjacent blank prefix or suffix can only increase this relaxed score.
    """
    states = {(0, False, False, 0): 0}
    for epoch in range(1, epochs):
        following = {}
        remaining = max(0, epochs-2-epoch)
        for (used, current, left, omitted), value in states.items():
            for right in (False, True):
                count = used+right
                if count > tiles or count+remaining < tiles or (right and epoch == epochs-1):
                    continue
                incoming = 11 if count == tiles else 22
                must_keep = (right and not used) or (current and used == tiles)
                for keep in ((True,) if must_keep else (False, True)):
                    immediate = min(40, 22*left + incoming*(right and keep))
                    target = count, right, current and keep, omitted+int(not keep)
                    following[target] = max(following.get(target, -1), value+immediate)
        states = following
    best = {}
    for (count, current, left, omitted), value in states.items():
        assert count == tiles and not current
        best[omitted] = max(best.get(omitted, 0), value+22*left)
    return {cuts: 44*tiles-value for cuts, value in best.items()}


def exhaustive(epochs, tiles):
    """Independently scatter each tile's requests to the two neighbors."""
    best = {}
    for times in combinations(range(1, epochs-1), tiles):
        for cuts in product((False, True), repeat=epochs-1):
            if not any(cuts[:times[0]]) or not any(cuts[times[-1]:]):
                continue
            load = [0]*epochs
            for t in times:
                if cuts[t-1]:
                    load[t-1] += 11 if t == times[-1] else 22
                if cuts[t]:
                    load[t+1] += 22
            delayed = 44*tiles-sum(min(40, v) for v in load)
            skipped = cuts.count(False)
            best[skipped] = min(best.get(skipped, 44*tiles), delayed)
    return best


def job(tile, field, half, inverse):
    return ((tile*11+field) << 13) | (field << 4) | (half << 3) | (2 if inverse else 1)


def construct():
    rows, local = [], []
    first = 0
    runs = [(17, 25)]+[(19, 34)]*5+[(16, 26)]
    for length, early in runs:
        slots = [[] for _ in range(length+2)]
        if first:
            local.append(len(rows))
        pre = [job(127, f, 1, True) for f in range(11)] if not first else []
        post = []
        for offset in range(length):
            tile = first+offset
            for f in range(11):
                for half in (0, 1):
                    if tile != 127 or not half:
                        slots[offset].append(job(tile, f, half, True))
                    slots[offset+2].append(job(tile, f, half, False))

        # Each interior double request has room for 40 of its 44 jobs.
        # Advance some inverses, then defer forwards to the other end.
        moved = 0
        for i, jobs in enumerate(slots):
            while len(jobs) > 40:
                inverse = moved < early
                tile = first+i if inverse else first+i-2
                word = job(tile, moved%11, 0, inverse)
                jobs.remove(word)
                if inverse:
                    pre.append(word)
                else:
                    post.append(word)
                moved += 1
        slots[0].extend(pre[:18])
        slots[1].extend(pre[18:])
        slots[length].extend(post[:18])
        slots[length+1].extend(post[18:])
        for epoch, jobs in enumerate(slots):
            row = waves.place(jobs, SLOTS)
            tile = first+epoch-1 if 1 <= epoch <= length else 255
            rows.append([word | ((tile if block >= 8 else 255) << 24)
                         for block, word in enumerate(row)])
        first += length
    assert first == 128 and len(rows) == 142
    return rows, tuple(local)


def ordered_queue(groups, inputs, outputs):
    """Use completed results first, then prepare inputs for the next group."""
    # Total jobs (including reservations) for each group. Stage four extra
    # inputs in group 0 and 21 in group 4 to fit their later deadlines.
    counts = [(279, 0), (480, 0), (660, 220), (660, 528),
              (505, 660), (232, 648), (0, 480), (0, 280)]
    queue = deque()
    for i, (length, (ni, nf)) in enumerate(zip(groups, counts, strict=True)):
        # The first forward and last inverse batches are already reserved.
        for _ in range(nf - 22*(i >= 2)):
            queue.append(outputs.popleft())
        queue.extend([0]*(40*length-ni-nf))
        for _ in range(ni - 22*(i < 6)):
            queue.append(inputs.popleft())
    assert not inputs and not outputs
    return queue


def shortest(*, ordered=False):
    """Seven grid handoffs. Reserve the immediate slots, then fill by tile."""
    groups = (7, 12, 22, 30, 30, 22, 12, 7)
    assert sum(groups) == 142 and sum(groups[1:-1]) == 128
    barriers = list(accumulate(groups[:-1]))
    local = tuple(t for t in range(1, 142) if t not in barriers)
    slots = [[] for _ in range(142)]

    def jobs(tile, inverse):
        return [job(tile, field, half, inverse) for half in (0, 1) for field in range(11)]

    for start in barriers[:-1]:
        slots[start-1].extend(jobs(start-7, True))
    for stop in barriers[1:]:
        slots[stop].extend(jobs(stop-8, False))
    reserved = {word for row in slots for word in row}
    assert len(reserved) == 264
    inv = [word for tile in range(128) for word in jobs(tile, True)]
    fwd = [word for tile in range(128) for word in jobs(tile, False)]
    inputs = deque(word for word in inv[-11:]+inv[:-11] if word not in reserved)
    outputs = deque(word for word in fwd if word not in reserved)
    if ordered:
        queue = ordered_queue(groups, inputs, outputs)
    else:
        queue = inputs + deque([0]*48) + outputs
    rows = []
    for epoch, jobs_here in enumerate(slots):
        for _ in range(40-len(jobs_here)):
            word = queue.popleft()
            if word:
                jobs_here.append(word)
        row = waves.place(jobs_here, SLOTS)
        tile = epoch-7 if 7 <= epoch < 135 else 255
        rows.append([word | ((tile if block >= 8 else 255) << 24)
                     for block, word in enumerate(row)])
    assert not queue
    return rows, local


def carry_group_limit():
    """At most five nonempty carry groups cannot fit the two deadline cones."""
    ratio = Fraction(40, 22)
    limit = 7*(2*ratio+2*ratio**2+ratio**3)
    assert limit < 128
    # Independently enumerate prefix capacities with each possible split
    # of the blank epochs and at most two groups on either side.
    def capacity(blanks, groups):
        carried = 0
        for _ in range(groups):
            carried = 40*(blanks+carried)//22
        return carried

    ceilings = []
    for blanks in range(15):
        previous, following = blanks, 14-blanks
        ceilings.append(min(capacity(previous, 3)+capacity(following, 2),
                            capacity(previous, 2)+capacity(following, 3)))
    assert max(ceilings) <= limit
    print("At most five carry groups, continuous and integer limits", float(limit), max(ceilings))


def minimum_live():
    """Bound the outer four carry counts by their input/output deadlines."""
    outer = []
    for before in range(1, 14):
        after = 14-before
        first = (40*before-11)//22
        last = 40*after//22
        left = (40*(before+first)-11)//22
        right = 40*(after+last)//22
        outer.append(left+right)
    assert max(outer) == 68
    # Neither middle group can be released at their shared barrier, and
    # the eleven wrap seeds belong to the last group.
    return 22*(128-max(outer))+11


def verify(rows, local):
    """Check bank placement, unique addresses, publication, wrap and liveness."""
    clean = []
    counts = Counter()
    for row in rows:
        for word, choices in zip(row, SLOTS, strict=True):
            packet = half_field(word & ~SELECT)
            bank = (word >> 2) & 1
            if packet is None:
                assert not bank
            else:
                assert bank < len(choices) and choices[bank] == (packet//2)%11, "bank"
            counts[word & 3] += 1
        clean.append([word & ~SELECT for word in row])
    assert counts == {0: 48, 1: 2816, 2: 2816}
    peaks = waves.group_audit(clean, local)
    times = {row[-1] >> 24: t for t, row in enumerate(rows) if row[-1] >> 24 != 255}
    gaps = Counter()
    for t, row in enumerate(clean):
        for word in row:
            index = half_field(word)
            if index is not None:
                gaps[abs(t-times[index//22])] += 1
    assert 0 not in gaps and sum(gaps.values()) == 5632
    assert waves.delays(rows, local) == 5632-gaps[1]
    return peaks, gaps


def controls(rows, local):
    broken = [row.copy() for row in rows]
    broken[0][0] ^= SELECT
    rejected(lambda: verify(broken, local), "bank")
    rejected(lambda: verify(rows, (1, *local)), "unpublished seed")
    broken = [row.copy() for row in rows]
    # Substitute another address of the same field in the same role.
    for t, row in enumerate(rows):
        for block, word in enumerate(row):
            if word & 3 == 1 and not word & 8:
                broken[t][block] ^= 8
                rejected(lambda: verify(broken, local), "duplicate column")
                return
    raise AssertionError("missing forward job")


def sparse_barrier_traffic(rows):
    """The seven-barrier plan bootstraps after seven pure inverse epochs.

    Seed sectors are cold in both directions. Prove this by intervening
    distinct tags before replacing the rotated access by ordinary row order.
    """
    tiles = []
    for row in rows:
        tile = row[-1] >> 24
        jobs = [(word & 3, half_field(word & ~SELECT)) for word in row]
        carry = list(range(22*tile, 22*tile+22)) if tile != 255 else []
        tiles.append(([idx for action, idx in jobs if action == 2],
                      carry, [idx for action, idx in jobs if action == 1]))
    assert all(inv and not carry and not fwd for inv, carry, fwd in tiles[:7])
    assert tiles[7][1][0] == 0
    lru = waves.lru
    totals = []
    for striped in (False, True):
        old = waves.trace_for(tiles, striped)
        edge, = [visit for visit in old if visit[1]]
        trace = [visit for visit in old if not visit[1]]
        at = 14  # One pure read and one pure write per initial epoch.
        for tag in edge[2]:
            for visits in (reversed(trace[:at]), iter(trace[at:])):
                intervening = set()
                for _, _, tags in visits:
                    if tag in tags:
                        break
                    intervening.update(tags)
                    if len(intervening) >= max(lru.CAPACITIES):
                        break
                assert len(intervening) >= max(lru.CAPACITIES)
        rotated = trace[:at]+[edge]+trace[at:]
        trace.insert(at, (False, False, edge[2]))
        for capacity in sorted(lru.CAPACITIES):
            assert lru.compressed(trace, 4, capacity) == lru.literal(rotated, 4, capacity)
            totals.append(sum(lru.compressed(trace, lru.ROWS, capacity)))
    return totals


def path_pairs(rows):
    """Inverse and forward epoch for each physical half-field, in tile order."""
    pairs = [[None, None] for _ in range(2816)]
    for epoch, row in enumerate(rows):
        for word in row:
            address = half_field(word & ~SELECT)
            if address is not None:
                pairs[address][2-(word & 3)] = epoch
    for i, (start, end) in enumerate(pairs):
        assert start < i//22+7 < end
    return pairs


def export_viewer(path, local, short, ordered):
    barriers = [i for i in range(1, 142) if i not in local]
    data = {"barriers": barriers, "inputs": path_pairs(short), "early": path_pairs(ordered)}
    for mode, expected in (("inputs", 2728), ("early", 1331)):
        counts = [sum(start < cut <= end for start, end in data[mode]) for cut in barriers]
        print(mode, "live at the seven barriers", counts)
        assert max(counts) == expected
    path.write_text("// Generated by gfn_family_column_adjacency24.py --viewer\n"
                    "const schedule = " + dumps(data, separators=(",", ":")) + ";\n")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--viewer", type=Path, help="Export the two verified path tables for Pages")
    args = parser.parse_args()
    for epochs in range(4, 10):
        for tiles in range(2, epochs-1):
            assert exhaustive(epochs, tiles) == delay_floor(epochs, tiles)
    floors = delay_floor(142, 128)
    assert max(k for k, delayed in floors.items() if delayed <= 467) == 6
    assert [floors[k] for k in range(8)] == [463]*7+[471]
    rates = (Fraction("1.415535"), Fraction("2.055690"))
    step = Fraction("5269.105334318")*Fraction(492295285250, 489359784594)
    hurdle = [ceil(step/(100*rate)) for rate in rates]
    print("Mixed microseconds, one-percent barrier counts", float(step), hurdle)
    assert floors == {k: lower_bound(k) for k in range(140)}
    print("Cuts and delay floors", [(k, floors[k]) for k in (0, 6, 7, 12, 13, *hurdle, 49, 61)])
    rows, local = construct()
    assert local == (19, 40, 61, 82, 103, 124)
    peaks, gaps = verify(rows, local)
    assert gaps[1] == 5632-floors[6]
    controls(rows, local)
    tags = [x[0] | ((x[1] if len(x) > 1 else 15) << 4) for x in SLOTS]
    image = b"".join(pack("<143I36x", *block) for block in zip(*rows, tags, strict=True))
    assert len(image) == 24320
    assert sha256(image).hexdigest() == "4f057e357f9e8b22fa52b222953c4edfe05f6013bb711553d890bb992008f630"
    print("New table", len(image), sha256(image).hexdigest())
    print("Retained cuts, peaks, gap histogram", 141-len(local), peaks, sorted(gaps.items()))
    original = [assign(row) for row in words(parity.kernel.table())]
    assert waves.delays(original, ()) == 467
    baseline = waves.traffic(original)
    trial = waves.traffic(rows)
    print("Control and trial sectors", baseline, trial)
    print("Phase then striped, 3, 3.5 and 4 MiB, extra us at 320 GB/s",
          [(a-b)/10000 for a,b in zip(trial, baseline, strict=True)])
    print("Free local barrier gross us and percent", [(float(6*r),float(600*r/step)) for r in rates])
    carry_group_limit()
    short, local = shortest()
    peaks, gaps = verify(short, local)
    assert len(local) == 134 and 5632-gaps[1] == floors[134]
    print("Minimum grid cuts, peaks, delayed", 141-len(local), peaks, 5632-gaps[1])
    sectors = sparse_barrier_traffic(short)
    # Each immediate job avoids a fill and a drain for each of two tags.
    all_cold = 2816 * 2 * 6 + 128 * 2 + 12
    assert sectors == [waves.lru.ROWS * (all_cold - gaps[1] * 4)] * 6
    print("Seven-barrier sectors", sectors)
    print("Seven-barrier extra us", [(a-b)/10000 for a, b in zip(sectors, baseline, strict=True)])
    print("Seven-barrier gross us", [float(len(local)*rate) for rate in rates])
    ordered, cuts = shortest(ordered=True)
    new_peaks, new_gaps = verify(ordered, cuts)
    assert cuts == local and new_gaps[1] == gaps[1]
    assert new_peaks[0] == minimum_live() == 1331
    assert sparse_barrier_traffic(ordered) == sectors
    print("Reordered peaks, percent drop, sectors", new_peaks,
          100*(peaks[0]-new_peaks[0])/peaks[0], sectors[0])
    if args.viewer:
        export_viewer(args.viewer, local, short, ordered)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable schedule checks")
    main()
