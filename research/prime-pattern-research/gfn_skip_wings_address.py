"""Check the outer exchange, shared transpose and global pitches of the GFN column wings."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

from gfn_ring_indices import FIELDS, LAST, PITCH, PLANE, ROWS, SIZE, TILES, WIDTH


CONTROL = {
    "gfn_skip_transform.cuh": "bee1612c6aa8bd2ccafaa3982fdb720402268e6dec3733b7368c652e91d7bba0",
    "gfn_skip_ring.cuh": "529137742e8aad08e3b2bda16e1e137030a3f3a523359377cc924434b4325bf2",
}


def outer(lane):
    """Physical lane bits 4 and 8 exchange places at the outer boundary."""
    return (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)


def tags(forward, *, peer=16, flip=None, offset=None):
    """Compare each physical transfer with a logical branch, row and column tag."""
    if flip is None:
        flip = 2 if forward else 5
    if offset is None:
        offset = 2 if forward else 5
    seen = set()
    errors = 0
    for lane in range(512):
        h = (lane >> 4) & 1
        for reg in range(16):
            if forward:
                # Base 1 sends its high outputs. Base 2 consumes them at odd positions.
                other = reg & 1
                source = lane ^ (peer*other)
                word = ((reg//2) ^ (offset*other)) + 8*other
                outside = outer(source)//16 + 32*(word ^ (flip*((source >> 4) & 1)))
                actual = (source % 16, ((outside//16) & 1) ^ (word//8), outside % 256)
                expected = (lane % 16, h, outer(lane)//16 % 16 + 16*(reg ^ (5*h)))
            else:
                # Base 2 sends odd positions. Base 1 consumes them at high positions.
                other = reg//8
                source = lane ^ (peer*other)
                word = 2*((reg % 8) ^ (offset*other)) + other
                branch = outer(source)//256
                actual = (source % 16, branch, outer(source)//16 % 16 + 16*(word ^ (11*branch)))
                outside = outer(lane)//16 + 32*(reg ^ (flip*h))
                expected = (lane % 16, h ^ other, outside % 256)
            seen.add((source, word))
            errors += actual != expected
    assert len(seen) == 8192
    return errors


def exchange():
    for forward in (True, False):
        assert tags(forward) == 0
        assert tags(forward, peer=8) == 4096
        assert tags(forward, flip=0) == 4096
        assert tags(forward, offset=0) == 4096
    print("Exchange tags 16384, 6 mutations at 4096 wrong tags each")


def slot(stride, lane, reg):
    raw = (16*(lane//stride)+reg)*stride + lane % stride
    return raw ^ (raw >> 4)


def shared_pass(stride, *, forward=False, correction=True):
    """Replay the generated slot XOR, factoring out one base address per lane."""
    locations = {}
    bad = old_bad = 0
    for warp in range(16):
        for reg in range(16):
            banks, old = set(), set()
            for lane in range(32*warp, 32*warp+32):
                logical = outer(lane) if stride == 256 else lane
                j = lane//16
                mask = 0
                if stride == 16:
                    mask = (j & 1)*8
                    if forward:
                        high = (j >> 3) & 2 if correction else 0
                        mask = 4*((j & 3) ^ high)
                old_slot = slot(stride, logical, mask) ^ slot(stride, 0, reg)
                address = old_slot ^ ((logical >> 4) & 16)
                assert 0 <= address < 8192 and address not in locations
                locations[address] = (lane, reg)
                banks.add(address % 32)
                old.add(old_slot % 32)
            bad += len(banks) != 32
            old_bad += len(old) != 32
    assert len(locations) == 8192 and bad == 0
    return locations, old_bad


def transpose():
    # The stride-256 table is the forward writer and the inverse reader.
    outer_side, old_outer = shared_pass(256)
    consumers, old_fwd = shared_pass(16, forward=True)
    producers, old_inv = shared_pass(16)
    unchanged, _ = shared_pass(16, forward=True, correction=False)
    moved = changed = 0
    for address, (lane, reg) in outer_side.items():
        branch, t = divmod(outer(lane)//16, 16)
        row = 16*branch + reg
        inner = 16*row + lane % 16
        # First undo the high-half orientation, then the old Base32 load mask.
        expected = (inner, (t ^ (8*branch)) ^ (4*(reg % 4)))
        assert consumers[address] == expected
        assert producers[address] == (inner, t ^ (8*(reg % 2)))
        # Equivalent producer-side correction, retaining the old Base32 load.
        assert unchanged[address ^ (136*branch)] == expected
        changed += unchanged[address] != expected
        moved += lane//32 != inner//32
    old_bad = 2*old_outer + old_fwd + old_inv
    assert changed == 4096 and old_bad == 512 and moved == 7680
    print("Shared requests 1024, conflicts 0, cross-warp words per direction", moved)
    print("Missing fold conflicts", old_bad, "omitted Base32 correction wrong words", changed)


def global_access(pitch, flip):
    """The inside uses ordinary order. Outside uses flip 2 to load and 5 to store."""
    seen, groups, gaps = set(), set(), set()
    for half in (0, 16):
        for warp in range(16):
            for reg in range(16):
                sectors = set()
                bases = []
                for lane in range(32*warp, 32*warp+32):
                    column = half + lane % 16
                    h = (lane >> 4) & 1
                    first = (outer(lane) if flip else lane)//16
                    row = first+32*(reg ^ (h*flip))
                    address = pitch*row + column
                    base = first + 32*((reg & flip) ^ (h*flip))
                    immediate = 32*pitch*(reg & ~flip)
                    assert address == pitch*base+column+immediate
                    assert 0 <= row < ROWS and (row, column) not in seen
                    seen.add((row, column))
                    sectors.add(address//8)
                    if lane % 16 == 0:
                        bases.append(row)
                assert len(sectors) == 4
                gaps.add(abs(bases[1]-bases[0]))
                groups.add((reg ^ flip)-reg)
    assert len(seen) == PLANE and len(groups) == 2**flip.bit_count()
    if flip:
        assert gaps == ({48, 80} if flip == 2 else {80, 112, 144, 176})
    return len(groups)


def global_layout():
    counts = [global_access(PITCH, 0)]
    for flip in (2, 5):
        full = global_access(PITCH, flip)
        assert global_access(WIDTH, flip) == full
        counts.append(full)
    assert counts == [1, 2, 4]
    # Every factored 512-by-32 tile above uses bases aligned to whole sectors.
    wide, packed = set(), set()
    for field in range(FIELDS):
        last_read = {}
        for tile in range(TILES):
            src = field*SIZE + tile*WIDTH
            dst = ((tile % 3)*FIELDS+field)*PLANE
            assert src % 8 == dst % 8 == 0
            assert divmod(src, SIZE) == (field, tile*WIDTH)
            assert divmod(dst, FIELDS*PLANE) == (tile % 3, field*PLANE)
            assert src + (ROWS-1)*PITCH + WIDTH <= FIELDS*SIZE
            assert dst + PLANE <= 3*FIELDS*PLANE
            wide.add(src)
            packed.add(dst)
            # The final inverse stays in place at epoch zero, so its slot
            # becomes live at the carry. No write may reach a live slot.
            first_write = tile+1 if tile == LAST else tile
            assert first_write > last_read.get(dst, -1)
            last_read[dst] = tile+2
    assert len(wide) == FIELDS*TILES and len(packed) == 3*FIELDS
    print("Global requests 2560, sectors per request 4, inside/forward/inverse bases", *counts)
    print("Wide tile bases", len(wide), "ring tile bases", len(packed), "words per image", FIELDS*SIZE)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable address checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("controls", nargs="*", type=Path, help="generated scaled-root worker directories")
    for folder in cli.parse_args().controls:
        for name, digest in CONTROL.items():
            assert sha256((folder/name).read_bytes()).hexdigest() == digest
        print(folder.name, "pinned baseline transform and ring")
    exchange()
    transpose()
    global_layout()
