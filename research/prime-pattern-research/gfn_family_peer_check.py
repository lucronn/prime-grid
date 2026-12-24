"""Independent address and vector-clock audit of the staged B dispatch."""

BLOCKS, EPOCHS = 40, 142
TILES, FIELDS, ROWS, WIDTH = 128, 11, 512, 32
PLANE = ROWS * WIDTH
REGIONS = TILES * FIELDS * PLANE // 256


def clocks(waits):
    """Latest completed epoch on each source block, including this event."""
    assert len(waits) == BLOCKS * EPOCHS
    history = []
    for node, peers in enumerate(waits):
        epoch, block = divmod(node, BLOCKS)
        clock = history[node - BLOCKS].copy() if epoch else [-1] * BLOCKS
        for source in peers:
            assert 0 <= source < epoch * BLOCKS and source % BLOCKS != block
            clock = list(map(max, clock, history[source]))
        clock[block] = epoch
        history.append(clock)
    return history


def region(address):
    """Index a 16-row × 16-column rectangle by any of its word addresses."""
    return 2 * (address // (16 * WIDTH)) + (address % WIDTH) // 16


def check(mapped, waits):
    """Check 142 epoch rows plus one bank-tag row, each with 40 words.

    waits[40*epoch+block] lists earlier peer node IDs. Each block also
    executes its own nodes in order. Return (regions, bootstrap words).
    """
    if not __debug__:
        raise RuntimeError("Enable ordering assertions")
    assert len(mapped) == EPOCHS + 1 and all(len(row) == BLOCKS for row in mapped)
    history = clocks(waits)

    def before(source, target):
        epoch, block = divmod(source, BLOCKS)
        assert source != target and history[target][block] >= epoch, (source, target)

    inverse, carry, forward = ([None] * REGIONS for _ in range(3))
    next_tile = [0] * BLOCKS
    seeds = {}
    for epoch, row in enumerate(mapped[:-1]):
        for block, word in enumerate(row):
            node = epoch * BLOCKS + block
            action = word & 3
            if action:
                assert action in (1, 2)
                owners = forward if action == 1 else inverse
                offset = (word & 0x00ffe008) << 1
                field = (offset // PLANE) % FIELDS
                slot = (word >> 2) & 1
                assert (mapped[-1][block] >> (4 * slot)) & 15 == field
                assert (word >> 4) & 15 == field and offset < TILES * FIELDS * PLANE
                # The two column phases cover the same half of all 512 rows.
                for start in range(offset, offset + PLANE, 16 * WIDTH):
                    index = region(start)
                    assert owners[index] is None
                    owners[index] = node

            tile = word >> 24
            if tile == 255:
                continue
            assert block >= 8 and tile == next_tile[block] < TILES
            next_tile[block] += 1
            first = (block - 8) * 16
            for field in range(FIELDS):
                base = (tile * FIELDS + field) * PLANE
                for half in (0, 16):
                    index = region(base + first * WIDTH + half)
                    assert carry[index] is None
                    carry[index] = node
                if tile == 0:
                    # initialize() reads two words from the preceding row.
                    for lane in range(32):
                        local = ((first + lane // 2) * WIDTH - 2 + lane % 2) % PLANE
                        address = ((TILES - 1) * FIELDS + field) * PLANE + local
                        assert address not in seeds
                        seeds[address] = node

    assert all(count == TILES for count in next_tile[8:])
    for owners in (inverse, carry, forward):
        assert None not in owners
    for start, middle, end in zip(inverse, carry, forward, strict=True):
        before(start, middle)
        before(middle, end)
    assert len(seeds) == 2 * ROWS * FIELDS
    for address, reader in seeds.items():
        index = region(address)
        before(inverse[index], reader)
        before(reader, carry[index])
    return REGIONS, len(seeds)
