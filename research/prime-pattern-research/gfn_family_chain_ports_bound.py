"""Count requests for columns with distinct input and output permutations."""

from itertools import product


ROWS, FIELDS, PHASES = 512, 11, 128
HALVES = 2 * FIELDS * PHASES
STEPS = 1584


def exchange(job):
    """Swap the phase parity with the column half, keeping the field fixed."""
    phase, offset = divmod(job, 2 * FIELDS)
    return job + ((phase % 2) - (offset % 2)) * (1 - 2 * FIELDS)


def jobs():
    # In each image a physical half labels every sixteenth-word row segment
    # at a fixed offset in a 16,384-word plane. Check the two directions.
    target = set(range(HALVES))
    assert {exchange(job) for job in target} == target
    for job in target:
        other = exchange(job)
        assert exchange(other) == job
        assert job // 2 % FIELDS == other // 2 % FIELDS
        assert job // (2 * FIELDS) % 2 == other % 2
        assert job % 2 == other // (2 * FIELDS) % 2
    aliases = sum(exchange(job) != job for job in target)
    assert aliases == HALVES // 2
    print("jobs per direction, unsafe cycles on aliasing", HALVES, aliases // 2)


def slot(owner):
    # Middle vector order inside each group of eight.
    return owner // 8 * 8 + (owner % 2) * 4 + owner % 8 // 2


def address(layout, row, phase, owner):
    job = 2 * FIELDS * phase + owner // 16
    if layout == "paired":
        job = exchange(job)
    if layout in ("inner", "outer"):
        # Pack one job's two rows in a line. Move the selected row bit to
        # the least significant position, preserving the other row bits.
        step = 1 if layout == "inner" else 16
        pair = row // (2 * step) * step + row % step
        return 16 * (job * ROWS + 2 * pair + row // step % 2) + slot(owner) % 16
    return 32 * (job // 2 * ROWS + row) + 16 * (job % 2) + slot(owner) % 16


def requests(words):
    assert len(set(words)) == len(words)
    return len({v // 8 for v in words}), len({v // 32 for v in words})


def column(layout, step):
    found = set()
    locations = set()
    for row in range(ROWS):
        if row & step:
            continue
        for first in (0, 16):
            words = [address(layout, r, 0, o)
                     for r in (row, row + step) for o in range(first, first + 16)]
            found.add(requests(words))
            locations.update(words)
    assert len(locations) == 32 * ROWS
    # A change of field or phase shifts each half by a whole number of
    # lines, possibly toggling its position inside the line.
    assert len(found) == 1
    return found.pop()


def middle(layout):
    counts = set()
    for mask in (0, 4, 8, 12):
        visited = set()
        for warp, start in product(range(8), range(0, 16, 4)):
            words = []
            for lane in range(32 * warp, 32 * (warp + 1)):
                g = lane
                for lo, hi in ((1, 7), (3, 5)):
                    if (g >> lo ^ g >> hi) & 1:
                        g ^= (1 << lo) + (1 << hi)
                packet = [address(layout, 0, g % PHASES, 2 * (i ^ mask) + g // PHASES)
                          for i in range(start, start + 4)]
                assert packet[0] % 4 == 0 and packet == list(range(packet[0], packet[0] + 4))
                words.extend(packet)
            warp_cost = requests(words)
            counts.add(warp_cost)
            for i in range(0, 128, 32):
                assert requests(words[i:i+32]) == (4, warp_cost[1] // 4)
            visited.update(words)
        assert visited == {address(layout, 0, t, o) for t, o in product(range(PHASES), range(32))}
    assert len(counts) == 1
    return counts.pop()


def carry(layout):
    normal = {requests([address(layout, 0, t, o) for o in range(32)]) for t in range(PHASES)}
    seed = set()
    for r, t in product(range(ROWS), (126, 127)):
        words = [address(layout, (r - 1) % ROWS, t, 31)]
        words.extend(address(layout, r, t, o) for o in range(31))
        seed.add(requests(words))
    assert len(normal) == len(seed) == 1
    return normal.pop(), seed.pop()


def compare(label, inside, outside):
    m = middle(inside)
    d = column(inside, 1)
    a, seed = carry(outside)
    e = column(outside, 16)
    moves = {requests([address(inside, 0, t, owner) for t in range(start, start + 32)])
             for owner, start in product(range(32), range(0, PHASES, 32))}
    assert len(moves) == 1
    move = moves.pop()
    totals = []
    for i, ordinary in enumerate((4, 1)):
        main = 2 * STEPS * 32 * m[i]
        pipeline = 2 * (STEPS - 1) * (PHASES * (d[i] + e[i] + a[i]) + seed[i])
        conversion = 2 * PHASES * (ordinary + move[i])
        totals.append(ROWS * FIELDS * (main + pipeline + conversion))
    assert m[1] % 4 == 0
    print(label, "M D A E", m[1] // 4, d[1], a[1], e[1], "seeds", seed, "moves", move,
          "span sectors, lines", *totals)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable address and traffic checks")
    jobs()
    paired = compare("paired", "paired", "paired")
    permuted = compare("in-place", "inner", "outer")
    split = compare("disjoint", "paired", "chain")
    assert paired == [36_664_534_016, 18_339_740_672]
    assert paired[0] == split[0] == permuted[0]
    assert split[1] < paired[1] < permuted[1]
    print("Disjoint saving", paired[1] - split[1], f"{1 - split[1] / paired[1]:.8%}")
