"""Independent address replay of the 128 by 16,384 signed middle split."""

from collections import Counter

from gfn_discovery_middle_nine_map import inverse_slot, nine_slot


ROWS = 128
FIELDS = 11
WORDS = 16_384
THREADS = 1_024


def outer(lane):
    """One warp covers a fixed r, half of c, and all four siblings."""
    warp, local = divmod(lane, 32)
    return local // 8, warp // 2, 8 * (warp % 2) + local % 8


def swap_column(col):
    change = ((col >> 3) ^ (col >> 10)) & 3
    return col ^ (change << 3) ^ (change << 10)


def owner(u):
    """Swap the high and low bits of the inverse output owner."""
    return 2 * (u & 1) + u // 2


def global_words(inverse):
    # Row and field select a whole 32-word line within each 4096-word tile.
    # Check one line position for the variable column bits, then all line bases.
    seen = set()
    lines = sectors = unpermuted = 0
    for base in range(0, THREADS, 32):
        for strip in range(4):
            for j in range(4):
                before = set()
                after = set()
                for lane in range(base, base + 32):
                    u, r, c = outer(lane)
                    g = 4 * (owner(u) if inverse else u) + j
                    col = 4096 * strip + 256 * g + 16 * r + c
                    packed = swap_column(col)
                    assert swap_column(packed) == col
                    # Work back from the expected packed 32-word line.
                    tile = 128 * strip + 64 * (r & 1) + 32 * (c >> 3) + 8 * j + r // 2
                    assert packed == 32 * tile + 8 * (g >> 2) + (c & 7)
                    before.add(col)
                    after.add(packed)
                assert len(after) == 32 and not seen.intersection(after)
                seen.update(after)
                lines += len({word // 32 for word in after})
                sectors += len({word // 8 for word in after})
                unpermuted += len({word // 32 for word in before})
    assert seen == set(range(WORDS))
    assert (lines, sectors, unpermuted) == (512, 2048, 2048)
    print("Inverse, per-block sectors, packed and natural lines", inverse, sectors, lines, unpermuted)


def shuffles():
    """Route tags (sibling, natural digit, r, c) against the reference masks."""
    forward = set()
    inverse = set()
    damaged = 0
    for lane in range(THREADS):
        u, r, c = outer(lane)
        for d in range(4):
            peer = lane ^ (8 * d)
            b, other_r, other_c = outer(peer)
            assert b == u ^ d and (other_r, other_c) == (r, c)
            assert lane // 32 == peer // 32
            for j in range(4):
                # Forward: producer u sends child b to b's register 4d+j.
                digit = 4 * u + j
                target = 4 * d + j
                assert target == digit ^ (4 * b)
                forward.add((peer, target))

                # Inverse: producer b sends a register to output owner u.
                source = 4 * ((b >> 1) ^ owner(d)) + j
                digit = source ^ (8 * (b & 1))
                assert digit == 4 * owner(u) + j
                inverse.add((peer, source))
                damaged += digit != 4 * u + j
    assert len(forward) == len(inverse) == WORDS
    assert damaged == WORDS // 2
    print("Digits each way, shuffles per warp each way, wrong inverse owners", WORDS, 12, damaged)


def port(stride, boundary, mask):
    """Record the register-to-address permutation and the owner of each word."""
    width = 4 if stride == 16 else 1
    owners = [-1] * WORDS
    slots = [-1] * WORDS
    groups = conflicts = 0
    for base in range(0, THREADS, 32 // width):
        for start in range(0, 16, width):
            banks = set()
            unrotated = set()
            for lane in range(base, base + 32 // width):
                for component in range(width):
                    digit = (start + component) ^ mask(lane)
                    if stride == 256:
                        b, r, c = outer(lane)
                        g = digit
                    else:
                        b, local = divmod(lane, 256)
                        g, low = divmod(local, 16)
                        r, c = (digit, low) if stride == 16 else (low, digit)
                    raw = 256 * g + 16 * r + c
                    slot = nine_slot(raw)
                    assert inverse_slot(slot) == raw
                    rotate = b if boundary else 0
                    word = 4096 * b + (slot ^ rotate)
                    if width == 4:
                        if component == 0:
                            vector = word // 4
                        assert word == 4 * vector + (component ^ rotate)
                    assert 0 <= word < WORDS and owners[word] == -1
                    owners[word] = lane
                    slots[16 * lane + start + component] = word
                    banks.add(word % 32)
                    unrotated.add(slot % 32)
            assert len(banks) == 32
            conflicts += len(unrotated) != 32
            groups += 1
    assert groups == 512 and conflicts == (512 if stride == 256 else 0)
    assert min(owners) >= 0 and len(set(slots)) == WORDS
    return owners, slots


def compare_registers(outer_slots, inner_slots, boundary, backward):
    """Replay the reference masks in logical order, independently of lane order."""
    for tag in range(WORDS):
        b, raw = divmod(tag, 4096)
        g, tail = divmod(raw, 256)
        r, c = divmod(tail, 16)
        middle = 256 * b + 16 * g + c
        if boundary:
            lane = 64 * r + 32 * (c // 8) + 8 * b + c % 8
            mask = 8 * (g & 1) if backward else 4 * (g & 3)
            slot = outer_slots[16 * lane + g]
            partner = 16 * middle + (r ^ mask)
        else:
            lane = 256 * b + 16 * g + r
            mask = 0 if backward else 4 * (r & 2)
            slot = outer_slots[16 * middle + r]
            partner = 16 * lane + (c ^ mask)
        assert slot == inner_slots[partner]
        assert slot != inner_slots[partner ^ 2]


def exchanges():
    def plain(lane):
        return 0

    def forward(lane):
        return 4 * ((lane // 16) & 3)

    def inverse(lane):
        return 8 * ((lane // 16) & 1)

    def terminal(lane):
        return 4 * (lane & 2)

    previous = None
    contacts = []
    for source, dest, put, get in (
        (256, 16, plain, forward),
        (16, 1, plain, terminal),
        (1, 16, plain, plain),
        (16, 256, inverse, plain),
    ):
        boundary = 256 in (source, dest)
        writer, written = port(source, boundary, put)
        reader, read = port(dest, boundary, get)
        if source > dest:
            compare_registers(written, read, boundary, False)
        else:
            compare_registers(read, written, boundary, True)
        if previous is not None:
            assert previous == writer  # No other thread reuses a live shared word.
        moved = sum(a != b for a, b in zip(writer, reader))
        cross = sum(a // 32 != b // 32 for a, b in zip(writer, reader))
        assert boundary or not cross
        contacts.append((moved, cross))
        previous = reader
    assert contacts == [(16256, 15872), (15360, 0), (15360, 0), (16256, 15872)]
    print("Shared bytes, bank groups, moved and cross-warp words", 4 * WORDS, 4096, contacts)


def orientation():
    # The two new forward reverse flags are prefix bit 1 at each depth.
    paths = Counter()
    for p in range(ROWS):
        first = 512 + 4 * p
        for warp in range(32):
            rotation = warp // 8
            paths[p >> 1 & 1, p & 1, rotation] += FIELDS
            for local in range(32):
                lane = 32 * warp + local
                b = local // 8
                row = first + b
                sub = 16 * first + lane // 16
                leaf = 256 * first + lane
                assert (row >> 2) - 128 == p
                assert (row >> 1 & 2) == 2 * (p & 1)
                assert row & 3 == b
                assert sub // 16 == leaf // 256 == first + rotation
                assert 4 * (sub & 3) == 4 * (lane // 16 % 4)
                assert 8 * (sub & 1) == 8 * (lane // 16 % 2)
                assert (leaf & 2) == (lane & 2)
    assert len(paths) == 16 and set(paths.values()) == {2816}
    bases = {4096 * f + 32 * p for f in range(FIELDS) for p in range(ROWS)}
    assert bases == set(range(0, FIELDS * 4096, 32))
    print("Warp paths, warps per path, total warps", len(paths), 2816, sum(paths.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the address checks")
    orientation()
    for direction in (False, True):
        global_words(direction)
    shuffles()
    exchanges()
