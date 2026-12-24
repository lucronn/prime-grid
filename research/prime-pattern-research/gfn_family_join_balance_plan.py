"""Reassign complete carry rows in the measured 142-epoch column table."""

from hashlib import sha256
from struct import pack

from gfn_discovery_shift_order import half_field, rejected
from gfn_dither_device import initializer
from gfn_family_column_slots import SELECT, SLOTS
from gfn_family_four_timing_elf import DISPATCH
from gfn_family_ordinal_link import rows
from gfn_five_sources import _replace


def digest(tables):
    image = b"".join(pack("<152I", *row, *([0]*(152-len(row))))
                     for table in tables for row in table)
    assert len(image) == 48640
    return sha256(image).hexdigest()


def partition():
    return [(384+16*b, 16) if b < 8 else (12*(b-8), 12) for b in range(40)]


def audit(table, layout):
    """Check physical owners and strict deadlines, including spare seed reads."""
    assert len(table) == len(layout) == 40
    jobs = {}
    owner = {}
    when = {}
    seeds = []
    for block, (row, (first, width)) in enumerate(zip(table, layout, strict=True)):
        assert len(row) == 143
        assert 0 <= first <= 512-16 and width in (12, 16), "unsafe seed"
        tag = row[-1]
        assert (tag & 15, tag >> 4) == (SLOTS[block]+(15,))[:2], "bank tag"
        for lane in range(16):
            digit = first+lane
            # The two adjacent seed lanes recover the last two digits of
            # the preceding row. Only row zero negates both transmitted values.
            for c in (-2, -1):
                index = (digit*4096+c) % (1 << 21)
                local = (digit*32+c) % 16384
                assert (index//4096, index%32) == divmod(local, 32)
                assert index//4096 == (digit-1)%512 and index%4096 == 4096+c
                seeds.append((block, index//4096, digit == 0))
            if lane < width:
                assert digit not in owner, "duplicate row"
                owner[digit] = block, lane
        tile = 0
        for epoch, word in enumerate(row[:142]):
            packet = half_field(word & ~SELECT)
            if packet is not None:
                key = (word & 3, *divmod(packet, 22))
                assert key not in jobs, "duplicate column"
                assert (tag >> (4*bool(word & SELECT))) & 15 == packet//2 % 11, "bank"
                jobs[key] = epoch
            if word >> 24 != 255:
                assert word >> 24 == tile, "tile order"
                when[block, tile] = epoch
                tile += 1
        assert tile == 128, "tile count"

    assert sorted(owner) == list(range(512)) and len(jobs) == 5632
    assert len(seeds) == 1280 and sum(sign for _, _, sign in seeds) == 2
    for tile in range(128):
        first = min(when[b, tile] for b in range(40))
        last = max(when[b, tile] for b in range(40))
        for packet in range(22):
            assert jobs[2, tile, packet] < first <= last < jobs[1, tile, packet], "deadline"
    end = max(jobs[2, 127, p] for p in range(1, 22, 2))
    for reader, previous, _ in seeds:
        writer, _ = owner[previous]
        assert end < when[reader, 0] < when[writer, 127], "seed overwrite"
    # Each row owns the same slot across all 128 tiles. The seven
    # predecessor words stay local even when there is a gap in the schedule.
    assert sum(width for _, width in layout)*128*32 == 1 << 21


def controls(table):
    layout = partition()
    rejected(lambda: audit(table, [(383, 16)]+layout[1:]), "duplicate row")
    rejected(lambda: audit(table, layout[:-1]+[(500, 12)]), "unsafe seed")
    for column, bit, reason in ((1, 24, "tile order"), (142, 0, "bank tag")):
        bad = [row.copy() for row in table]
        bad[0][column] ^= 1 << bit
        rejected(lambda: audit(bad, layout), reason)
    bad = [row.copy() for row in table]
    bad[0][0] ^= SELECT
    rejected(lambda: audit(bad, layout), "bank")
    # Exchange a bootstrap inverse job with an idle slot, preserving
    # its physical block and bank. The late read must fail a time check.
    bad = [row.copy() for row in table]
    for row in bad:
        packet = half_field(row[0] & ~SELECT)
        if packet is None:
            continue
        free = next((i for i in range(1, 142) if not row[i] & 3), None)
        if free is not None:
            row[free] |= row[0] & 0xffffff
            row[0] &= 0xff000000
            try:
                audit(bad, layout)
            except AssertionError as error:
                assert str(error) in ("deadline", "seed overwrite")
                return
            raise AssertionError("accepted late input")
    raise AssertionError("no test slot")


def build(source):
    # Derive a third translation unit from the archived fourth-power dispatch.
    all_rows = rows(source.split("static constexpr U dispatch_words", 1)[1])
    plain, old = all_rows[:40], all_rows[40:]
    assert digest((plain, old)) == DISPATCH
    assert all(len(row) == 142 for row in plain) and all(len(row) == 143 for row in old)
    new = [row.copy() for row in old]
    for e in range(142):
        tile = old[8][e] >> 24
        for b in range(40):
            assert old[b][e] >> 24 == (255 if b < 8 else tile)
            new[b][e] = old[b][e] & 0xffffff | tile << 24
    audit(new, partition())
    controls(new)
    source = _replace(source, initializer(map(initializer, old)), initializer(map(initializer, new)))
    source = source.replace("namespace ring", "namespace balance").replace("ring::", "balance::")
    for scalar in (1, 3):
        source = source.replace(f"Kernel s{scalar}()", f"Kernel j{scalar}()")
    source = _replace(source, "return (block-8)*warps;",
                      "return block<8 ? 384+16*block : 12*(block-8);")
    # All 512 lanes must execute the seed barrier. Each ordinary warp
    # processes either a whole row or no row through the complete launch.
    advance = "                advance<A>(work,draws,a.carry,first,t,edge_slope,parity,next);"
    source = _replace(source, advance, "                if (id<8 || lane<896)\n    "+advance)
    return source, digest((plain, new)), old, new
