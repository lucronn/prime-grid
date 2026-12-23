"""Check eight-column packets against K's unchanged 512-thread column transform."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path


CHOSEN = 53
ROOT_ROWS = 2 + 32 + 512 + 8192
TWIN_OFFSET = 8 * (131072 + 3 * ROOT_ROWS + 10 - 14 * ROOT_ROWS)


def check_source(path):
    """Use a staged K header or reconstruct it from the existing K generator."""
    if path is None:
        from gfn_discovery_centered_pair import variant
        from gfn_discovery_parity_kernel import rounded, sources

        source = variant(sources(), "skipped")[rounded.LAYOUT]
    else:
        source = path.read_text()
    header = "".join(source.split())
    body = source.split("PAIR_INLINE void column_phase(", 1)[1].split("\n}", 1)[0]
    phase = "".join(body.split())
    for statement in (
        "return (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4);",
        "const int raw = (16*(lane/Stride)+digit)*Stride+lane%Stride;",
        "return raw^(raw>>4);",
        "return slot<Stride>(logical,mask)^((logical>>4)&16);",
        "int forward_mask(int t) { return (t&3)*4; }",
        "int inverse_mask(int t) { return (t&1)*8; }",
        "constexpr int root_rows = 2+32+512+8192;",
        "constexpr int deep = 131072;",
        "constexpr int padding = 10;",
        "constexpr int short_inverse = 3*(2+32+512+8192)+padding;",
        "constexpr int single_capacity = deep+short_inverse-14*root_rows;",
        "sizeof(RootTwin)==16 && sizeof(Root)==8",
        "sizeof(Bank)==2831232",
        "Root first[single_capacity]; RootTwin twins[7*root_rows];",
        "constexpr int prior = (Base-2)/15;",
        "const int i = start-Base;",
        "const int j = Base-1-i;",
        "constexpr int plane = 7*prior+(2*(Depth-1)+int(Inverse))*Base;",
        "constexpr int common = 7*prior+6*Base;",
        "normal = table->twins[plane+i];",
        "mirror = table->twins[plane+j];",
        "shared = table->twins[common+i];",
        "reflected = table->twins[common+j];",
    ):
        assert "".join(statement.split()) in header, statement
    for statement in (
        "input_pitch=32;", "output_pitch=32;", "outer=column_lane(lane);",
        "outside=lane%16+(outer/16)*32;", "inside=lane%16+(lane/16)*32;",
        "first=2+outer/256;", "second=32+lane/16;",
        "column_run<false,4,2>(y,q,table,first);",
        "column_run<true,4,2>(y,q,table,first);",
        "column_run<false,4,32>(x,q,table,second);",
        "column_run<true,4,32>(x,q,table,second);",
        "store=column_slot<256>(outer,0);", "load=column_slot<256>(outer,0);",
        "store=column_slot<16>(lane,inverse_mask(second));",
        "load=column_slot<16>(lane,forward_mask(second));",
    ):
        assert statement in phase, statement
    for digit in range(16):
        assert f"src[(Inverse?inside:outside)+{digit}*32*input_pitch]" in phase
        assert f"dst[(Inverse?outside:inside)+{digit}*32*output_pitch]" in phase
        for stride in (16, 256):
            for side in ("store", "load"):
                assert f"scratch[{side}^slot<{stride}>(0,{digit})]" in phase
    shuffles = [line for line in source.splitlines() if "__shfl_xor_sync(" in line]
    assert len(shuffles) == 16 and all(line.endswith(",16);") for line in shuffles)
    old = Path(__file__).with_name("gfn_ring_split.cuh").read_text()
    assert "return (u&119) | ((u&8)<<4) | ((u&128)<<1);" in old
    print("K column source SHA256", sha256(source.encode()).hexdigest())


def root_sectors(warp, stride, inverse):
    """Count each source RootTwin read separately before any cache reuse."""
    base = 2 if stride == 256 else 32
    rows = {lane // stride for lane in warp}
    assert all(0 <= i < base for i in rows)
    mirror = {base - 1 - i for i in rows}
    first = TWIN_OFFSET + 16 * 7 * ((base - 2) // 15)
    assert first % 32 == 0
    sectors = 0
    for depth in (1, 2, 3):
        plane = 2 * (depth - 1) + int(inverse)
        accesses = [(plane, rows)]
        if depth >= 2:
            accesses.append((plane, mirror))
        if depth == 3:
            accesses.extend(((6, rows), (6, mirror)))
        for offset, indices in accesses:
            addresses = {first + 16 * (offset * base + i) for i in indices}
            sectors += len({address // 32 for address in addresses})
    return sectors


def check_side(lanes, stride, inverse):
    """Check a transpose side as bijections on logical and physical addresses."""
    slots = {}
    words = set()
    conflicts = 0
    roots = 0
    for start in range(0, len(lanes), 32):
        warp = lanes[start:start+32]
        if stride == 256:
            # K interchanges lane bits 4 and 8 at the outer end.
            warp = [(v & 239) | ((v & 16) << 4) | ((v & 256) >> 4) for v in warp]
        roots += root_sectors(warp, stride, inverse)
        for digit in range(16):
            data = {32 * (32 * digit + lane // 16) + lane % 16 for lane in warp}
            assert len(data) == 32 and len({word // 8 for word in data}) == 4
            words.update(data)
            banks = set()
            for lane in warp:
                group, offset = divmod(lane, stride)
                mask = 8 * (group % 2) if inverse else 4 * (group % 4)
                if stride == 256:
                    mask = 0
                raw = (16 * group + mask) * stride + offset
                delta = digit * stride
                slot = raw ^ (raw >> 4) ^ ((lane >> 4) & 16) ^ delta ^ (delta >> 4)
                logical = (16 * group + (digit ^ mask)) * stride + offset
                assert slot == logical ^ (logical >> 4) ^ ((logical >> 8) & 16)
                assert 0 <= slot < 8192 and slot not in slots
                slots[slot] = logical
                banks.add(slot % 32)
            if len(banks) != 32:
                conflicts += 1
    width = len(lanes) // 32
    assert words == {row * 32 + col for row in range(512) for col in range(width)}
    # All possible offsets start on a full 32-byte sector and partition the tile.
    assert {word + offset for word in words for offset in range(0, 32, width)} == set(range(16384))
    assert len(slots) == len(set(slots.values())) == width * 512
    return slots, conflicts, roots


def check(lanes):
    narrow = len(lanes) == 256
    assert sorted(lanes) == [i for i in range(512) if not narrow or i % 16 < 8]
    assert all(lanes[u ^ 16] == v ^ 16 for u, v in enumerate(lanes))
    results = []
    for inverse in (True, False):
        inside, inner_bad, inner_roots = check_side(lanes, 16, inverse)
        outside, outer_bad, outer_roots = check_side(lanes, 256, inverse)
        assert inside == outside
        assert (outer_roots, inner_roots) == ((56, 112) if narrow else (112, 112))
        results.append(inner_bad + outer_bad)
    return tuple(results)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--header", type=Path, help="Archived K gfn_pair_transform.cuh")
    check_source(parser.parse_args().header)
    assert check(list(range(512))) == (0, 0)
    old = [(u & 119) | ((u & 8) << 4) | ((u & 128) << 1) for u in range(256)]
    assert check(old) == (128, 128)
    failures = {}
    for a in range(33, 64, 2):
        failures[a] = check([u ^ ((u & 8) * a) for u in range(256)])
    inverse = [a for a, (bad, _) in failures.items() if not bad]
    both = [a for a, bad in failures.items() if bad == (0, 0)]
    assert inverse == list(range(49, 64, 2)) and both == [53, 55, 61, 63]
    assert failures[49] == (0, 128) and CHOSEN == min(both)
    print("Conflict-free inverse, both directions", inverse, both)
    print("Conflicts per 256 requests (inverse, forward), old, 49, 53",
          (128, 128), failures[49], failures[CHOSEN])
    print("Narrow packet, both directions: 512 shared requests, 4 sectors per data warp")
    print("RootTwin sectors per direction, wide / two narrow", 224, 336)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable address checks")
    main()
