"""Check the communication cut and a separate eight-column dispatch proposal."""

from fractions import Fraction
from math import isqrt


N = 1 << 21
PITCH = 4096
ROWS = N // (2 * PITCH)
TILES = PITCH // 32
GAPS = {0, 44, 88, 131}
MOD = 12289


def carry_groups():
    """Project one tile of the four-strip carry onto each packed complex column."""
    owners = {}
    for group in range(32):
        for warp in range(16):
            for lane in range(32):
                row = group % 8 + 32 * (group // 8) + 8 * (warp // 4) + 128 * (lane // 8)
                col = 8 * (warp % 4) + lane % 8
                assert (row, col) not in owners
                owners[row, col] = group
    groups = [[] for _ in range(32)]
    for r in range(ROWS):
        g = owners[r, 0]
        assert all(owners[row, c] == g for row in (r, r + ROWS) for c in range(32))
        assert owners[r ^ 64, 0] == g ^ 16
        groups[g].append(r)
    assert all(len(rows) == 8 for rows in groups)
    return groups


def column_matrices():
    """Exact evaluation in a small field. A surviving minor also survives over C."""
    assert all(MOD % k for k in range(2, isqrt(MOD) + 1))
    root = pow(11, (MOD - 1) // (4 * ROWS), MOD)
    assert pow(root, 2 * ROWS, MOD) == MOD - 1
    values = [pow(root, 4 * j + 1, MOD) for j in range(ROWS)]
    assert len(set(values)) == ROWS and all(pow(t, ROWS, MOD) == pow(root, ROWS, MOD)
                                             for t in values)
    shift = sum(ROWS // n for n in (4, 16, 64, 256))
    assert shift == 85
    # In the inverse direction use the transpose to cut on the fixed carry side.
    for name, offset, sign in (("forward", -shift, 1), ("inverse", 2 * shift, -1)):
        matrix = [[pow(t, offset + sign * r, MOD) for r in range(ROWS)] for t in values]
        yield name, matrix


def rank_outside(matrix, rows, owner, group):
    """Row reduction restricted to the entries outside this CTA."""
    pivots = {}
    for j, output in enumerate(matrix):
        if owner[j] == group:
            continue
        vector = [output[r] for r in rows]
        for col, value in enumerate(vector):
            if not value:
                continue
            if col not in pivots:
                scale = pow(value, -1, MOD)
                pivots[col] = [x * scale % MOD for x in vector]
                break
            for k in range(col, len(rows)):
                vector[k] = (vector[k] - value * pivots[col][k]) % MOD
        if len(pivots) == len(rows):
            break
    return len(pivots)


def cut_check():
    groups = carry_groups()
    layouts = {
        "one carry CTA": [0] * ROWS,
        "two carry CTAs": [j // 128 for j in range(ROWS)],
        "stripes": [j % 32 for j in range(ROWS)],
        "runs": [j // 8 for j in range(ROWS)],
        "separate": [32] * ROWS,
    }
    for name, matrix in column_matrices():
        for label, owner in layouts.items():
            total = 0
            for group, rows in enumerate(groups):
                rank = rank_outside(matrix, rows, owner, group)
                assert rank * ROWS >= len(rows) * (ROWS - owner.count(group))
                total += rank
            assert total >= ROWS - 8
            if label == "one carry CTA":
                assert total == ROWS - 8
            if label == "separate":
                assert total == ROWS
            print(name, label, "crossing complex dimensions", total)
    mib = 4 * N // 2**20
    print("Two directions, store and load, minimum MiB", 4 * mib * (ROWS - 8) // ROWS)


def check_scratch():
    """A 16x16 complex column, eight columns per block. Check both phase orders."""
    slots = []
    images = []
    conflicts = 0
    for first in (True, False):
        used = set()
        words = set()
        for reg in range(16):
            for warp in range(4):
                shared = []
                global_sectors = set()
                for lane in range(32):
                    index, w = divmod(32 * warp + lane, 8)
                    u, v = (reg, index) if first else (index, reg)
                    slot = 136 * u + 8 * v + w
                    used.add(slot)
                    shared.append(slot)
                    base = 2 * (16 * u + v) * PITCH
                    offsets = (w, w + 8) if first else (2 * w, 2 * w + 1)
                    words.update(base + index for index in offsets)
                    global_sectors.add((base + offsets[0]) // 8)
                    if not first:
                        assert offsets[0] % 2 == 0
                assert len(global_sectors) == (4 if first else 8)
                for start in (0, 16):
                    group = shared[start:start + 16]
                    assert len({slot % 16 for slot in group}) == 16
                    if not first:
                        unpadded = {(slot - 8 * (slot // 136)) % 16 for slot in group}
                        assert len(unpadded) == 8
                        conflicts += 1
        assert len(used) == 2048 and max(used) < 16 * 136
        slots.append(used)
        assert len(words) == 4096
        images.append(words)
    assert slots[0] == slots[1]
    assert images[0] == images[1]
    assert 32768 + 2 * 4368 <= 41600
    bytes_used = 41600 + 16 * 136 * 8
    assert bytes_used <= 65536
    print("Shared bytes, free, unpadded conflict groups", bytes_used, 65536 - bytes_used, conflicts)


def schedule():
    """Use the four idle upper roles in each direction. Strip 3 of tile 127 seeds wrap."""
    carries = [e for e in range(132) if e not in GAPS]
    assert len(carries) == TILES
    jobs = {}
    for tile, epoch in enumerate(carries):
        for strip in range(4):
            if (tile, strip) == (127, 3):
                jobs["inverse", tile, strip] = (0, 4)
            else:
                jobs["inverse", tile, strip] = (epoch - 1, strip)
            jobs["forward", tile, strip] = (epoch + 1, strip + 4)
    assert len(jobs) == len(set(jobs.values())) == 1024
    assert all(0 <= e < 132 and 0 <= b < 8 for e, b in jobs.values())
    for col in range(PITCH):
        tile, strip = divmod(col // 8, 4)
        before = jobs["inverse", tile, strip][0]
        after = jobs["forward", tile, strip][0]
        assert before < carries[tile] < after
        if col >= PITCH - 2:
            assert before < carries[0] < carries[tile]
    # Count only the already proposed lower jobs, without their field assignments.
    pending, ready, tile = 2624, 0, 0
    occupied = []
    for epoch in range(132):
        forwards = max(0, ready - (0 if epoch == 131 else 19))
        ready -= forwards
        inverses = min(pending, 40 - forwards)
        pending -= inverses
        if epoch not in GAPS:
            occupied.append(forwards + inverses)
            ready += 20 + tile % 2
            tile += 1
    assert pending == ready == 0 and min(occupied) > 8
    print("Column jobs, unused upper slots, minimum active lower jobs",
          len(jobs), 8 * 132 - len(jobs), min(occupied))
    return jobs


def price():
    # Per lane: arithmetic, conversion, endpoint, internal, shared, roots and barrier.
    forward = 400 + 32 + 32 + 16 + 32 + 10 + 1
    inverse = forward + 20
    current = Fraction(forward + inverse, 32)
    paired = Fraction(800 + 840 + 2 * (64 + 32 + 16 + 32 + 10 + 1), 64)
    assert 16 * 641 + 4 * inverse < 16 * (591 + 409)
    upper = Fraction(len(GAPS) * 40 * 4 * inverse, N // 32)
    roots = Fraction((2048 - 1024) * 2 * 15 * 32, 2**20)
    print("Aggregate operations per real, old, new, increase", float(paired),
          float(current), float(current - paired))
    print("Extra root MiB, maximum incremental peak operations", float(roots), float(upper))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cut_check()
    check_scratch()
    schedule()
    price()
