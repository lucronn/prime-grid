"""Independent address and dependency checks for the 76-block signed ring."""

from collections import Counter


FIELDS = 11
ROWS = 512
PITCH = 4096
WIDTH = 32
TILES = PITCH // WIDTH
SIZE = ROWS * PITCH
PLANE = ROWS * WIDTH
LAST = TILES - 1


def columns(narrow_pitch=WIDTH, swap=True):
    """Factor out the field and tile bases, checked separately in schedule()."""
    for outside in (False, True):
        seen = set()
        for half in range(2):
            for register in range(16):
                for warp in range(16):
                    wide, narrow = set(), set()
                    for thread in range(32):
                        lane = warp * 32 + thread
                        outer = (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)
                        logical = outer if outside and swap else lane
                        row = logical // 16 + 32 * register
                        column = half * 16 + lane % 16
                        ordinary = row * PITCH + column
                        packed = row * narrow_pitch + column
                        assert divmod(packed, WIDTH) == divmod(ordinary, PITCH)
                        # Undo the outside wing permutation from the physical row.
                        source = (row % 32) * 16 + column % 16
                        if outside and bool(source & 16) != bool(source & 256):
                            source ^= 272
                        assert (source, row // 32, column // 16) == (lane, register, half)
                        seen.add(packed)
                        wide.add(ordinary // 8)
                        narrow.add(packed // 8)
                    assert len(wide) == len(narrow) == 4
        assert seen == set(range(ROWS * WIDTH))


def interfaces(field_stride=PLANE):
    """Match column-block bases to lift and emit offsets at both half-row starts."""
    for t in range(TILES):
        current = (t % 3) * FIELDS * PLANE
        for piece in range(2 * FIELDS):
            field, half = divmod(piece, 2)
            wide = field * SIZE + t * WIDTH + half * 16
            narrow = ((t % 3) * FIELDS + field) * PLANE + half * 16
            for row in range(ROWS):
                local = row * WIDTH + half * 16
                index = row * PITCH + t * WIDTH + half * 16
                assert wide + row * PITCH == field * SIZE + index
                assert narrow + row * WIDTH == current + field * field_stride + local


def schedule(slots=3, hold=True):
    """Check each field, half and 16-row subset at every grid barrier."""
    work = {("wide", t, f, h, r): ("input", t)
            for t in range(TILES) for f in range(FIELDS)
            for h in range(2) for r in range(32)}
    previous = set()
    counts = Counter()
    for epoch in range(TILES + 2):
        reads, writes = {}, {}

        def access(block, region, tile, field, half, rows, stage, store=False):
            slot = tile if region == "wide" else tile % slots
            key = region, slot, field, half, rows
            if store:
                assert key not in writes
                writes[key] = block, (stage, tile)
            else:
                assert work.get(key) == (stage, tile)
                reads[key] = reads.get(key, 0) | (1 << block)

        for block in range(76):
            if block < 44:
                inverse = block < 22 or epoch == 0
                if block < 22:
                    if epoch >= LAST:
                        continue
                    tile = epoch
                elif epoch == 0:
                    tile = LAST
                elif epoch == 1:
                    continue
                else:
                    tile = epoch - 2
                field, half = divmod(block % 22, 2)
                counts["inverse" if inverse else "forward"] += 1
                for rows in range(32):
                    if inverse:
                        target = "wide" if tile == LAST and hold else "ring"
                        access(block, "wide", tile, field, half, rows, "input")
                        access(block, target, tile, field, half, rows, "inverse", True)
                    else:
                        access(block, "ring", tile, field, half, rows, "carry")
                        access(block, "wide", tile, field, half, rows, "output", True)
            elif 1 <= epoch <= TILES:
                tile, rows = epoch - 1, block - 44
                source = "wide" if tile == LAST else "ring"
                counts["carry"] += 1
                for field in range(FIELDS):
                    if tile == 0:
                        # Row zero of the group needs the preceding group's last row.
                        for group in ((rows - 1) % 32, rows):
                            access(block, "wide", LAST, field, 1, group, "inverse")
                    for half in range(2):
                        access(block, source, tile, field, half, rows, "inverse")
                        access(block, "ring", tile, field, half, rows, "carry", True)

        # Same-block reads finish before stores at the transpose or lift barrier.
        # Other blocks cannot depend on a write from the same epoch.
        if epoch:
            assert previous.intersection(reads)
        for key, (owner, label) in writes.items():
            assert not (reads.get(key, 0) & ~(1 << owner))
            work[key] = label
        previous = set(writes)
    assert counts == {"inverse": 2816, "forward": 2816, "carry": 4096}
    assert all(label == ("output", key[1]) for key, label in work.items()
               if key[0] == "wide")


def records(rotate=True, last_lane=31, bank_xor=16, local_sign=False):
    """Use signed one-based slope tags so a reversed wrap cannot vanish."""
    for block in range(32):
        start = 16 * block
        shared = [None] * 544
        # Warp zero computes the 16 pairs. Odd threads publish each record.
        inputs = []
        for lane in range(32):
            row = start + lane // 2
            prior = (row - int(rotate)) % ROWS
            index = prior * PITCH + PITCH - 2 + lane % 2
            assert index == (row * PITCH - 2 + lane % 2) % SIZE
            inputs.append(index + 1)
            if lane & 1:
                shared[528 + lane // 2] = (inputs[lane], inputs[lane - 1])
        for tile in range(TILES):
            for warp in range(16):
                first = (start + warp) * PITCH + tile * WIDTH
                edge = 512 + (tile & 1) * 16 + warp
                assert edge != edge ^ bank_xor
                # A record names the slope and the slope used in its quotient.
                for col in range(32):
                    lane = warp * 32 + col
                    prior = (edge ^ bank_xor) if col == 0 else lane - 1
                    out = edge if col == last_lane else lane
                    if col:
                        assert divmod(prior, 32) == (warp, col - 1)
                    else:
                        assert prior == 512 + (1 - tile % 2) * 16 + warp
                    prev = shared[prior]
                    assert prev is not None
                    i = first + col
                    sign_index = (start + warp) * WIDTH + col if local_sign else i
                    incoming = -prev[0] if sign_index == 0 else prev[0]
                    assert incoming == (i if i else -SIZE)
                    assert prev[1] == ((i - 2) % SIZE + 1 if i != 1 else -SIZE)
                    shared[out] = (i + 1, incoming)


def reject(test, **mutation):
    try:
        test(**mutation)
    except AssertionError:
        return
    raise AssertionError(f"undetected {test.__name__} mutation: {mutation}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    columns()
    interfaces()
    schedule()
    records()
    reject(columns, narrow_pitch=16)
    reject(columns, swap=False)
    reject(interfaces, field_stride=SIZE)
    reject(schedule, slots=2)
    reject(schedule, hold=False)
    reject(records, rotate=False)
    reject(records, last_lane=30)
    reject(records, bank_xor=0)
    reject(records, local_sign=True)
    print("Verified", SIZE * FIELDS, "words per stage, 129 epoch boundaries,",
          SIZE, "carry dependencies and nine mutation alarms")
