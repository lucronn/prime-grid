"""Rotate the middle image's 128 tile ordinals to shorten global displacements."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from struct import pack


FIELDS = 11
PLANE = 16_384
STRIDE = FIELDS * PLANE
TABLE_DIGEST = "add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197"
MIDDLE_DIGEST = "1228fda584c2faa538ebe43cae818e9e212ee3dba8caf509f985a45f7916cb21"


def tile(t):
    """Physical tile for logical t. Preserve the 32-word lines inside each field."""
    assert 0 <= t < 128
    return 16 * (t % 8) + t // 8


def table(source):
    """Remap just the resident dispatch. Its bank selector is bit 2.

    Bits 4..7 redundantly held the field number in this table. Use 4..10 for
    the physical carry tile and retain the logical tile in the high byte.
    The global-root control still needs its field number in bits 4..7.
    """
    if not __debug__:
        raise RuntimeError("Enable dispatch checks")
    rows = [list(map(int, row.split(","))) for row in re.findall(r"\{([\d, ]+)\}", source)]
    assert len(rows) == 40 and all(len(row) == 143 for row in rows)
    image = b"".join(pack("<143I36x", *row) for row in rows)
    assert sha256(image).hexdigest() == TABLE_DIGEST
    jobs = set()
    for block, row in enumerate(rows):
        tag = row[-1]
        carries = []
        for epoch, old in enumerate(row[:-1]):
            carry = old >> 24
            new = old & 0xff00000f
            if carry != 255:
                carries.append(carry)
                new |= tile(carry) << 4
            action = old & 3
            if action:
                t, field = divmod((old >> 13) & 2047, FIELDS)
                bank = (old >> 2) & 1
                assert field == (old >> 4) & 15 == (tag >> (4 * bank)) & 15
                new |= (tile(t) * FIELDS + field) << 13
                # Decode the actual launch address, including the half-plane.
                half = (old >> 3) & 1
                offset = (new & 0x00ffe008) << 1
                assert offset == (tile(t) * FIELDS + field) * PLANE + half * 16
                jobs.add((action, offset))
            assert new >> 24 == carry and (new & 15) == (old & 15)
            if carry != 255:
                physical = (new >> 4) & 127
                assert 8 * (physical % 16) + physical // 16 == carry
            row[epoch] = new
        assert carries == (list(range(128)) if block >= 8 else [])
        assert row[-1] == tag
    assert len(jobs) == 2 * 128 * FIELDS * 2
    return "{" + ", ".join("{" + ", ".join(map(str, row)) + "}" for row in rows) + "}"


def middle(source):
    """Change only B. Expose four read bases and two write bases to the compiler."""
    start = source.index("void __launch_bounds__(256,3) both(")
    end = source.index("\n}", start)
    body = source[start:end]
    replacements = [
        ("const int row = row_start(physical);",
         "const int row = 512 + ((physical & 31) << 4) + (physical >> 5);"),
        ("const int pos = ((permuted/32)*fields+field)*16384+physical*32+permuted%32;",
         """constexpr int pitch = fields*16384;
    const int pos = ((permuted >> 5)*16*fields + field)*16384
                    + physical*32 + (permuted & 31);"""),
        ("const int sub = row*16+lane/16;", "const int sub = row*16+(lane >> 4);"),
        ("for (int i=0; i<16; ++i) x[i] = S(data[pos+tile_offset(i,forward_mask(row))]);",
         """for (int i=0; i<16; i+=4) {
        const U* base = data + (pos + (i ^ forward_mask(row))*pitch);
        #pragma unroll
        for (int j=0; j<4; ++j) x[i+j] = S(base[j*pitch]);
    }"""),
        ("for (int i=0; i<16; ++i) data[pos+tile_offset(i,inverse_mask(row))] = U(x[i]);",
         """for (int i=0; i<16; i+=8) {
        U* base = data + (pos + (i ^ inverse_mask(row))*pitch);
        #pragma unroll
        for (int j=0; j<8; ++j) base[j*pitch] = U(x[i+j]);
    }"""),
    ]
    for old, new in replacements:
        if body.count(old) != 1:
            raise ValueError("Unexpected B source at " + old)
        body = body.replace(old, new)
    return source[:start] + body + source[end:]


def check_addresses():
    """Factor the address check into tile/row, field and low five bits."""
    assert sorted(map(tile, range(128))) == list(range(128))
    assert tile(0) == 0 and tile(127) == 127
    lanes = [(lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2) for lane in range(256)]
    assert sorted(lanes) == list(range(256))
    rows = [(b >> 1) ^ (511 if b & 1 else 0) for b in range(512)]
    assert sorted(rows) == list(range(512))
    wrong_mask = 0
    for physical in rows:
        row = 512 + ((physical & 31) << 4) + (physical >> 5)
        assert row == 512 + (physical % 32) * 16 + physical // 32
        forward, inverse = (row & 3) * 4, (row & 1) * 8
        for mask, width in ((forward, 4), (inverse, 8)):
            assert mask % width == 0
            assert (width - 1) * STRIDE * 4 < 2**23
            covered = set()
            for lane_group in range(8):
                for i in range(16):
                    origin, digit = divmod(i, width)
                    base = 16 * lane_group + ((origin * width) ^ mask)
                    expected = tile(lane_group + 8 * (i ^ mask))
                    assert base + digit == expected
                    covered.add(expected)
                    wrong_mask += (i ^ forward) != (i ^ inverse)
            assert covered == set(range(128))
    # Each tile contributes all 11 contiguous planes of 512 lines of 32 words.
    words = len(rows) * 128 * FIELDS * 32
    assert words == 23_068_672 and wrong_mask * FIELDS * 32 == 2 * 17_301_504
    print("Words per direction, wrong-mask changes", words, wrong_mask * FIELDS * 16)
    print("Byte strides before and after", 8 * STRIDE * 4, STRIDE * 4)


def audit_control(listing):
    """Match each native 16 or 32 MiB pointer extension to its 64-bit base."""
    import gfn_discovery_middle_reuse_sass as native

    block = listing.split("Function : " + native.SYMBOLS["B"])[1].split("Function : ")[0]
    profile = native._profile(block)
    assert profile["hash"] == MIDDLE_DIGEST
    code = [line.strip().replace(".reuse", "") for _, line, _, _ in native.ROW.findall(block)]
    bases = {}
    loads, stores = [], []
    pairs = 0
    for pc, line in enumerate(code):
        base = re.match(r"IMAD.WIDE R(\d+), .*, c\[0x0\]\[0x160\]$", line)
        if base:
            bases[int(base[1])] = (pc, 0)
        add = re.fullmatch(r"IADD3 R(\d+), (P\d), R(\d+), (0x[12]000000), RZ", line)
        if add:
            dest, src = int(add[1]), int(add[3])
            high = f"IADD3.X R{dest+1}, RZ, R{src+1}, RZ, {add[2]}, !PT"
            assert high in code[pc+1:pc+10]
            origin, prior = bases[src]
            assert prior == 0
            bases[dest] = (origin, int(add[4], 16))
            pairs += 1
        if line.startswith(("LDG.E.SYS ", "STG.E.SYS ")):
            addr = re.search(r"\[R(\d+)(?:\+(-?0x[\da-f]+))?\]", line)
            origin, offset = bases[int(addr[1])]
            output = stores if line.startswith("STG") else loads
            output.append((origin, offset + int(addr[2] or "0", 16)))
    for port, width in ((loads, 4), (stores, 8)):
        origins = {origin for origin, _ in port}
        assert len(origins) == 16 // width
        for origin in origins:
            offsets = sorted(b for a, b in port if a == origin)
            assert offsets == [j * 8 * STRIDE * 4 for j in range(width)]
    assert pairs == 8
    print("B visits, spacing and waits", profile["visits"], profile["spacing"], profile["waits"])
    print("Address-extension instructions per warp and visits per square",
          2 * pairs, 2 * pairs * 512 * FIELDS * 8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the address checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="archived staged B source directory")
    parser.add_argument("--sass", type=Path, help="integrated cuobjdump assembly.txt")
    args = parser.parse_args()
    check_addresses()
    if args.source:
        for name, transform in (("gfn_family_column.inc", table), ("gfn_reuse_transform.cuh", middle)):
            changed = transform((args.source / name).read_text())
            print(name, "rotated SHA256", sha256(changed.encode()).hexdigest())
    if args.sass:
        audit_control(args.sass.read_text())
