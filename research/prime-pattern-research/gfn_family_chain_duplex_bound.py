"""Count field traffic directly from logical digit owners, independent of the kernels."""

from collections import defaultdict


ROWS, PHASES, FIELDS = 512, 128, 11
ROW_FIELDS = ROWS * FIELDS
STEPS = 1584


def address(row, owner, phase, exchange):
    sector, within = divmod(owner, 8)
    slot = 8 * sector + 4 * (within % 2) + within // 2
    if exchange:
        phase_bit = bool(phase & exchange)
        phase += exchange * (slot // 16 - phase_bit)
        slot = slot % 16 + 16 * phase_bit
    # All accesses in one instruction use one field. Choose field zero.
    return 32 * (ROW_FIELDS * phase + row) + slot


def contacts(words):
    return len({w // 8 for w in words}), len({w // 32 for w in words})


def middle_groups(image, mask, lanes):
    # Map the logical phase coordinates back to physical lane bits. Each
    # packet consists of four owners separated by two at one fixed phase.
    groups = defaultdict(list)
    for phase in range(PHASES):
        even_lane = sum(((phase >> bit) & 1) << position
                        for bit, position in enumerate((0, 7, 2, 5, 4, 3, 6)))
        for sector in range(4):
            for parity in (0, 1):
                packet = image[phase][8 * sector + parity:8 * sector + 8:2]
                assert packet[0] % 4 == 0
                assert packet == list(range(packet[0], packet[0] + 4))
                lane = even_lane + 2 * parity
                groups[sector ^ (mask // 4), lane // lanes].extend(packet)
    assert len(groups) == 1024 // lanes
    counts = {contacts(words) for words in groups.values()}
    assert len(counts) == 1
    return counts.pop()


def verify(exchange, carry_lines, middle_lines, move_lines, seed_lines):
    image = [[address(0, owner, phase, exchange) for owner in range(32)]
             for phase in range(PHASES)]
    assert {w for phase in image for w in phase} == {
        32 * ROW_FIELDS * phase + slot for phase in range(PHASES) for slot in range(32)}
    assert {contacts(words) for words in image} == {(4, carry_lines)}
    # Each column half is contiguous and occupies half of one line.
    for words in image:
        for half in (words[:16], words[16:]):
            assert min(half) % 16 == 0 and max(half) - min(half) == 15
    for mask in (0, 4, 8, 12):
        assert middle_groups(image, mask, 32) == (16, middle_lines)
        service = middle_groups(image, mask, 8)
        assert service == (4, 2 if exchange == 1 else 4)
    # Each natural-order warp spans 32 consecutive phases within one owner.
    for owner in range(32):
        for start in range(0, PHASES, 32):
            words = [image[t][owner] for t in range(start, start + 32)]
            assert contacts(words) == (32, move_lines)
    for row in range(ROWS):
        # Every phase has the same half alignment. Check every row pairing.
        for offset in (1, 16):
            if row & offset:
                continue
            for half in (0, 16):
                words = [address(r, owner, 126, exchange) for r in (row, row ^ offset)
                         for owner in range(half, half + 16)]
                assert contacts(words) == (4, 2)
        for phase in (126, 127):
            words = [address((row - 1) % ROWS, 31, phase, exchange)]
            words.extend(address(row, owner, phase, exchange) for owner in range(31))
            assert contacts(words) == (5, seed_lines)
    print("exchange", exchange, "middle (sectors, lines) per 8 lanes", service)

    # Per row and field, one middle direction has 32 warp instructions.
    # Both column kernels each have two ports with 128 instructions apiece.
    middle = 2 * 32 * middle_lines
    columns = 4 * PHASES * 2
    carry = 2 * PHASES * carry_lines + 2 * seed_lines
    moves = 2 * PHASES * (1 + move_lines)
    return ROW_FIELDS * (STEPS * middle + (STEPS - 1) * (columns + carry) + moves)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    original = verify(0, 1, 16, 32, 2)
    paired = verify(1, 2, 8, 16, 3)
    control = verify(16, 2, 8, 16, 3)
    assert control == paired < original
    sectors = ROW_FIELDS * (STEPS * 2 * 32 * 16 + (STEPS - 1) * (6 * PHASES * 4 + 10)
                            + 2 * PHASES * (4 + 32))
    print("Field span sectors", sectors, "lines", original, paired)
    print("Line savings", original - paired, f"{1 - paired / original:.8%}")
