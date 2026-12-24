"""Retiming the two whole seed tiles for one 128-digit chain per upper lane."""

from gfn_discovery_shift_order import half_field, rejected, schedule
from gfn_family_column_slots import LOW, SELECT, SLOTS
from gfn_family_four_timing_elf import DISPATCH
from gfn_family_join_balance_plan import digest
from gfn_family_ordinal_link import rows


def column(word, tile, action):
    """Keep the original field, staged bank and half, changing only packet and role."""
    field = (word >> 4) & 15
    return ((11*tile+field) << 13) | (word & 0xfc) | action


def retime(row):
    # Repeat the old 33-job template for a complete seed tile and one
    # half of tile 0 per field. The upper lanes read each seed one epoch later.
    active = row[1] >> 24 == 0
    out = [255 << 24, (128 if active else 255) << 24, (129 if active else 255) << 24]
    first = row[0]
    if first & 3:
        if half_field(first & ~SELECT) < 22:
            out[0] |= column(first, 126, 2)
            out[1] |= column(first, 127, 2)
        else:
            out[0] |= column(first, 0, 2) ^ 8
            out[1] |= column(first, 0, 2)
    out[2] |= row[1] & LOW

    # At epoch 3 carry 0 runs alongside the inverses formerly at 11
    # and twenty from 12. This removes the old carry gap at 11. The
    # displaced forward jobs of tile 9 run together just after its carry.
    head = row[11] & LOW
    if (head & 3) == 1:
        head = column(head, 11, 2)
    out.append((row[1] & ~LOW) | head)
    out.extend(row[2:11])
    out.extend(row[12:130])
    out.extend(row[131:])
    packet = half_field(out[13] & ~SELECT)
    if packet is not None and packet//22 == 11 and packet % 22 < 20:
        out[13] = (out[13] & ~LOW) | column(out[13], 9, 1)

    # Drop the idle carry epoch 131. The old 138 template contains one
    # complete inverse and the first nine fields of one forward.
    template = row[138]
    role = template & 3
    assert role in (1, 2)
    out[131] = (row[130] & ~LOW) | column(template, 119 if role == 2 else 117, role)

    # Fill the released inverse slots with pending forwards. The two
    # field-10 halves of 118 stay at 132. Keep the late fields of 113..117.
    if role == 2:
        out[138] = template & ~LOW
        if ((template >> 4) & 15) != 10:
            out[138] |= column(template, 118, 1)
    late = row[130]
    out[139] = row[139] & ~LOW
    if (late & 3) == 1:
        if ((late >> 4) & 15) < 9:
            out[139] |= column(late, 125, 1)
        else:
            out[139] |= late & LOW
    return out


def audit(table):
    """Decode the physical words and enforce both the normal and seed lifetimes."""
    assert len(table) == 40
    inverse = {}
    clean = [[] for _ in range(142)]
    for block, row in enumerate(table):
        assert len(row) == 143
        assert (row[-1] & 15, row[-1] >> 4) == (SLOTS[block]+(15,))[:2], "bank tag"
        for epoch, word in enumerate(row[:-1]):
            tile = word >> 24
            if block >= 8 and epoch in (1, 2):
                assert tile == 127+epoch, "seed sequence"
                tile = 255
            else:
                assert tile == 255 or tile < 128, "bad opcode"
            clean[epoch].append((tile << 24) | (word & LOW & ~SELECT))
            packet = half_field(word & ~SELECT)
            if packet is None:
                assert not (word & SELECT), "idle selector"
                continue
            bank = (row[-1] >> (4*bool(word & SELECT))) & 15
            assert bank == packet//2 % 11, "bank"
            if (word & 3) == 2:
                inverse[packet] = epoch
    carries, gaps = schedule(clean)
    dates = carries[0]
    assert all(group == dates for group in carries), "carry alignment"
    for tile, read in ((126, 1), (127, 2)):
        for packet in range(22*tile, 22*(tile+1)):
            assert inverse[packet] < read < dates[0] < dates[tile], "seed deadline"
    assert dates[0] == 3 and dates[118] == 131 and dates[127] == 140
    return dates, gaps


def controls(table):
    for epoch, change, reason in ((142, 1, "bank tag"), (0, SELECT, "bank"),
                                  (1, 1 << 24, "seed sequence"), (2, 1 << 24, "seed sequence"),
                                  (3, 1 << 24, "carry sequence")):
        bad = [row.copy() for row in table]
        bad[8][epoch] ^= change
        rejected(lambda: audit(bad), reason)
    # Preserve bank selectors and the complete column inventory. Delay a
    # single inverse to its read epoch or advance a forward to its carry.
    for start, other, tile, reason in ((0, 1, 126, "seed deadline"),
                                       (1, 2, 127, "seed deadline"),
                                       (2, 4, 1, "late inverse"),
                                       (4, 3, 0, "early forward")):
        bad = [row.copy() for row in table]
        row = next(r for r in bad if r[start] & 3 and
                   ((r[start] & LOW) >> 13)//11 == tile and
                   (r[other] & 3) == 2)
        swap = (row[start] ^ row[other]) & LOW
        row[start] ^= swap
        row[other] ^= swap
        rejected(lambda: audit(bad), reason)


def build(source):
    original = rows(source.split("static constexpr U dispatch_words", 1)[1])
    plain, old = original[:40], original[40:]
    assert digest((plain, old)) == DISPATCH
    new = [retime(row) for row in old]
    audit(new)
    controls(new)
    return old, new


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable dispatch verification")
    from gfn_family_join_warm import Trial

    source = Trial.payload()["proposal.cu"]
    old, new = build(source)
    plain = rows(source.split("static constexpr U dispatch_words", 1)[1])[:40]
    dates, gaps = audit(new)
    print("Blocks, epochs, jobs", len(new), len(new[0])-1,
          sum(bool(w & 3) for row in new for w in row[:-1]))
    print("Seed epochs 1 and 2, idle epochs", sorted(set(range(142))-set(dates)-{1, 2}))
    print("I/C and C/F gaps", gaps)
    print("Retimed dispatch SHA-256", digest((plain, new)))
