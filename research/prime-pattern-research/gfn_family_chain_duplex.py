"""Generate and audit a two-phase packing of the existing consecutive carry image."""

from gfn_discovery_match_t4 import manifest
from gfn_dither_device import initializer
import gfn_family_chain_build as chain
import gfn_family_chain_map as layout
import gfn_family_chain_slots as slots
import gfn_family_join_balance as paired
from gfn_five_sources import _replace


CHAIN_SOURCE = "7be96aca014d494f7fbfb899b8655e003d9f1edd1457a56cfae7eb1b0e337a4b"
OFFSET = 0x00ffe008


def encode(word):
    if not word & 3:
        return word
    phase, field = divmod((word >> 13) & 2047, 11)
    half = (word >> 3) & 1
    plane = 11 * ((phase & ~1) | half) + field
    return (word & ~OFFSET) | (plane << 13) | ((phase & 1) << 3) | ((phase & 7) << 8)


def logical_word(word):
    """Recover the original column and wing from the effective pointer offset."""
    if not word & 3:
        assert not word & 0xffffff
        return word
    physical, start = divmod(2 * (word & OFFSET), layout.PLANE)
    tile, field = divmod(physical, layout.FIELDS)
    phase = 2 * (tile // 2) + start // 16
    assert phase < 128 and field == (word >> 4) % 16, "field"
    assert phase % 8 == (word >> 8) % 8, "wing"
    half = tile % 2
    # Every other row is a translation by 32. Check all 16 positions in this job.
    for slot in range(16):
        digit = layout.logical(phase, 16 * half + slot)
        owner, low = divmod(digit, 128)
        position = address(owner, low) + field * layout.PLANE
        assert position == (word & OFFSET) * 2 + slot and digit % 8 == phase % 8
    return ((word & 0xff0000f7) | ((phase * 11 + field) << 13) | (half << 3))


def address(owner, phase):
    old = layout.location(128 * owner + phase, True)
    # Transpose two axes of lengths 2 and 2 at strides 11*16384 and 16.
    difference = (old // 16) % 2 - phase % 2
    return old + difference * (layout.STRIDE - 16)


def tables(source):
    rows = slots.rows(source.split("static constexpr U dispatch_words", 1)[1])
    assert len(rows) == 80
    return rows[:40], rows[40:]


def dispatch(source):
    plain, old = tables(source)
    assert slots.digest((plain, old)) == chain.TABLE
    new = [[encode(word) for word in row[:-1]] + row[-1:] for row in old]
    source = _replace(source, initializer(map(initializer, old)), initializer(map(initializer, new)))
    source = _replace(source, "3*((word>>13)-(word>>4))&7u", "(word>>8)&7u")
    normal, physical = tables(source)
    assert normal == plain and physical == new
    decoded = [[logical_word(word) for word in row[:-1]] + row[-1:] for row in physical]
    assert decoded == old
    slots.audit(decoded)
    assert sum(bool(word & 3) for row in physical for word in row[:-1]) == 5632
    first = next(word for row in physical for word in row[:-1] if word & 3)
    for bit in (3, 8, 13):
        try:
            logical_word(first ^ (1 << bit))
        except AssertionError as error:
            assert str(error) == ("field" if bit == 13 else "wing")
        else:
            raise AssertionError("missed changed address or wing")
    return source, slots.digest((normal, physical))


def work(source):
    return _replace(source, """DIRECT_STEP U work_index(U i) {
    return (i&127u)*stride + slot(i>>7);
}""", """DIRECT_STEP U field_index(U owner, U t) {
    const U tile = (t&~1u) | ((owner>>4)&1u);
    return tile*stride + (slot(owner)&~16u) + ((t&1u)<<4);
}

DIRECT_STEP U work_index(U i) {
    return field_index(i>>7, i&127u);
}""")


def middle(source):
    source = _replace(source, "((g&127)*fields+field)*16384+physical*32+4*(g>>7)",
                      "((g&126)*fields+field)*16384+physical*32+4*(g>>7)+16*(g&1)")
    for mask in ("forward", "inverse"):
        source = _replace(source, f"vectors[(i^{mask}_mask(row))/2]",
                          f"vectors[chain::packet((i^{mask}_mask(row))>>2)]")
    return _replace(source, "DIRECT_STEP U auxiliary(U i)", """DIRECT_STEP U packet(U group) {
    return (group&1u)*2 + (group>>1)*(stride/4);
}

DIRECT_STEP U auxiliary(U i)""")


def build(data):
    assert manifest(data) == CHAIN_SOURCE
    image = data.copy()
    source, digest = dispatch(work(data[paired.UNIT]))
    image[paired.UNIT] = _replace(source, "work+t*stride+slot(source)", "work+chain::field_index(source,t)")
    image["fourth.h"] = middle(work(data["fourth.h"]))
    verifier = paired.prior.ELF
    image[verifier] = _replace(data[verifier], chain.TABLE, digest)
    print("Paired dispatch", digest, "source", manifest(image))
    return image


def check_middle():
    """Match masked vector tags at the shared-word interface in both directions."""
    original = layout.middle_scratch(256, False, False)
    proposed = layout.middle_scratch(256, True, False)
    for mask in (0, 4, 8, 12):
        reference = {}
        packed = {}
        starts = []
        for i in range(16):
            for lane in range(256):
                reference[original[256*i + lane]] = layout.outer(lane) + 256 * (i ^ mask)
        for i in range(0, 16, 4):
            group = (i ^ mask) >> 2
            for lane in range(256):
                g = layout.new_outer(lane)
                pos = (g & 126)*layout.STRIDE + 4*(g >> 7) + 16*(g & 1)
                start = pos + 8*(group & 1) + layout.STRIDE*(group >> 1)
                starts.append(start)
                for offset in range(4):
                    digit = g + 256 * ((i + offset) ^ mask)
                    assert start + offset == address(*divmod(digit, 128))
                    packed[proposed[(i + offset)*256 + lane]] = digit
        assert packed == reference and len(set(packed.values())) == 4096
        assert layout.traffic(starts, 4) == (32, 512, 256)
        for i in range(0, len(starts), 8):
            assert len({a//8 for a in starts[i:i+8]}) == 4
            assert len({a//32 for a in starts[i:i+8]}) == 2
    print("Paired middle per row, field, port", layout.traffic(starts, 4), "all four masks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable geometry checks")
    layout.verify()
    check_middle()
    build(chain.build(paired.Trial.payload()))
