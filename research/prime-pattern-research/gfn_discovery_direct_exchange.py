"""Signed predecessor and bank checks for the seven-word cooperative carry."""

from collections import Counter

from gfn_aligned_octet_placement import schedule
from gfn_ring_indices import FIELDS, LAST, PITCH, PLANE, ROWS, SIZE, TILES, WIDTH

WARPS = 16
LAYOUTS = {"alternating": 33, "reversed": 33, "two halves": 64, "padded": 65}


def slots(version, warp, tile):
    """Return destination addresses in lane order, then incoming addresses."""
    base = LAYOUTS[version]*warp
    lanes = range(WIDTH)
    odd = tile & 1
    if version == "alternating":
        out = [base+c+1-32*odd*(c == 31) for c in lanes]
        prior = [base+c+32*odd*(c == 0) for c in lanes]
    elif version == "reversed":
        row = [base+(c ^ (31*odd)) for c in lanes]
        out = [p+1-odd for p in row]
        prior = [p+odd for p in row]
    else:
        out = [base+((tile*32+c) & 63) for c in lanes]
        prior = [base+((tile*32+c-1) & 63) for c in lanes]
    return out, prior


def waves(addresses, width):
    """Count bank service waves for naturally aligned word groups."""
    span = WIDTH//width
    count = 0
    for start in range(0, len(addresses), span):
        banks = Counter()
        for addr in addresses[start:start+span]:
            if addr is not None:
                for i in range(width):
                    banks[(width*addr+i) % WIDTH] += 1
        count += max(banks.values())
    return count


def layouts():
    checks = 0
    for name, stride in LAYOUTS.items():
        bootstrap = [None]*WIDTH
        occupied = set()
        for warp in range(WARPS):
            last = stride*warp+(63 if stride >= 64 else 0)
            bootstrap[2*warp+1] = last
            row = set(range(stride*warp, stride*(warp+1)))
            assert row.isdisjoint(occupied)
            occupied.update(row)
            for tile in range(TILES):
                put, get = slots(name, warp, tile)
                assert len(set(put)) == WIDTH and last not in put
                assert get == [last, *put[:-1]]
                assert set(put+get) <= row
                last = put[-1]
                # Only the two parities change the bank pattern.
                if tile < 2:
                    for request in (put, get):
                        for width in (1, 2, 4):
                            assert waves(request, width) == width
                            checks += 1
        seed_waves = tuple(waves(bootstrap, w) for w in (1, 2, 4))
        assert seed_waves == ((16, 16, 16) if stride == 64 else (1, 2, 4))
        print(name, "bootstrap waves at widths 1, 2, 4", seed_waves)
    print("Regular bank checks, warm warp iterations", checks, len(LAYOUTS)*WARPS*TILES)


def predecessor(words, saved):
    """Lane 31 sends the previous value to lane zero, then retains its new word."""
    send = words[:31]+[saved]
    return [send[-1], *send[:31]], words[-1]


def physical():
    """One tag per whole f vector. The h tag records its own input f as well."""
    seams = bad_last = local_zero = wrap = bad_f = bad_h = 0
    for block in range(ROWS//WARPS):
        # All 32 lanes read the preceding row's final two positive positions.
        stamp = [((block*WARPS+lane//2)*PITCH-2+(lane & 1)) % SIZE+1
                 for lane in range(WIDTH)]
        for warp in range(WARPS):
            row = block*WARPS+warp
            odd = 2*warp+1
            early, late = stamp[odd ^ 1], stamp[odd]
            assert (early, late) == ((row*PITCH or SIZE)-1, row*PITCH or SIZE)
            # The first component carries the outer sign, the second the
            # input that the nonlinear h actually used at its positive index.
            edge = late if row else -late
            prior = (edge, early)
            for tile in range(TILES):
                start = row*PITCH+tile*WIDTH
                base = row*WIDTH
                scratch = (tile % 3)*FIELDS*PLANE+base
                assert divmod(scratch, FIELDS*PLANE) == (tile % 3, row*WIDTH)
                source = start if tile == LAST else scratch
                if tile == LAST:
                    assert source == row*PITCH+PITCH-WIDTH
                    bad_last += source != scratch
                else:
                    assert source == scratch
                local_zero += base == 0 and start != 0
                current = list(range(start+1, start+WIDTH+1))
                prev, edge = predecessor(current, edge)
                incoming, prior = predecessor(list(zip(current, prev)), prior)
                assert prev == [start or -SIZE, *range(start+1, start+WIDTH)]
                assert incoming[0] == ((start, start-1) if start else (-SIZE, SIZE-1))
                assert incoming[1] == (start+1, start or -SIZE)
                assert incoming[2:] == list(zip(range(start+2, start+WIDTH),
                                               range(start+1, start+WIDTH-1)))
                seams += prev[0] != current[-1] and incoming[0] != prior
                wrap += incoming[0][0] < 0
                if tile == 0:
                    bad_f += prev[0] != late
                    bad_h += incoming[0] != (late, early)
    assert (seams, bad_last, local_zero, wrap) == (65536, 512, 127, 1)
    assert bad_f == bad_h == 1
    print("Physical positions, stale seams, last tile, false wraps, true wrap",
          SIZE, seams, bad_last, local_zero, wrap)


def tile_major():
    """Independent carry epochs and in-place addresses for the short seam."""
    initial, preload, *rest = schedule(10)
    assert initial == (2, 0, 0) and preload == (20, 20, 0)
    # Two non-carry epochs fuse. The preload also takes the eleven odd halves.
    epochs = [preload, *rest]
    active = [i for i, (_, _, carry) in enumerate(epochs) if carry]
    assert len(epochs) == 142 and len(active) == TILES and active[0] == 1
    wrong_parity = sum((epoch ^ tile) & 1 for tile, epoch in enumerate(active))
    assert wrong_parity == 69
    planes = {tile*FIELDS+field for tile in range(TILES) for field in range(FIELDS)}
    assert planes == set(range(TILES*FIELDS))
    half = WARPS*WIDTH
    assert all((lane % half)//WIDTH == lane//WIDTH-WARPS for lane in range(half, 2*half))
    seeds = set()
    rows = set()
    for block in range(8, 40):
        for warp in range(WARPS):
            row = (block-8)*WARPS+warp
            assert row not in rows
            rows.add(row)
            for k in (0, 1):
                draw = (row*PITCH-2+k) % SIZE
                local = (row*WIDTH-2+k) % PLANE
                for field in range(FIELDS):
                    address = (LAST*FIELDS+field)*PLANE+local
                    tile_field, within = divmod(address, PLANE)
                    tile, source_field = divmod(tile_field, FIELDS)
                    source_row, col = divmod(within, WIDTH)
                    assert (source_field, col) == (field, WIDTH-2+k)
                    assert source_row*PITCH+tile*WIDTH+col == draw
                    seeds.add(address)
            for tile in range(TILES):
                start = (tile*FIELDS)*PLANE+row*WIDTH
                plane, local = divmod(start, PLANE)
                assert plane == tile*FIELDS and local+WIDTH <= PLANE
                assert local//WIDTH*PITCH+plane//FIELDS*WIDTH == row*PITCH+tile*WIDTH
    assert rows == set(range(ROWS)) and len(seeds) == 2*ROWS*FIELDS
    print("Tile-major epochs, parity errors, distinct seed words", len(epochs), wrong_parity, len(seeds))


def hazards():
    """Count stale vector reads under deliberately broken producer orderings."""
    counts = Counter()
    for mutation in ("normal", "alias", "missing warp", "missing block", "bad bootstrap"):
        memory = [None]*(33*WARPS)
        edges = [None]*WARPS
        for row in range(WARPS):
            if mutation == "missing block" and row:
                continue
            memory[33*row] = row, -1
            edges[row] = (row, -1, -3 if mutation == "bad bootstrap" else -2)
        for tile in range(2):
            for row in reversed(range(WARPS)):
                put, get = slots("reversed", row, tile)
                if mutation == "alias":
                    put[-1] = get[0]
                first = tile*WIDTH
                outgoing = [(row, first+col) for col in range(WIDTH)]
                incoming = [None]*WIDTH
                for col in reversed(range(WIDTH)):
                    memory[put[col]] = outgoing[col]
                    if mutation == "missing warp":
                        incoming[col] = memory[get[col]]
                if mutation != "missing warp":
                    incoming = [memory[p] for p in get]
                expected = [(row, first+col-1) for col in range(WIDTH)]
                counts[mutation] += sum(u != v for u, v in zip(incoming, expected, strict=True))
                if not tile:
                    counts[mutation+" h"] += edges[row] != (row, -1, -2)
    assert counts["normal"] == counts["normal h"] == 0
    assert counts["alias"] == 2*WARPS
    assert counts["missing warp"] == 2*WARPS*31
    assert counts["missing block"] == counts["missing block h"] == WARPS-1
    assert counts["bad bootstrap h"] == WARPS
    print("Damaged vector and initial h read counts", dict(+counts))
    # Negating the input to a floor does not negate the result of the floor.
    assert (4+16384)//65536 == 0 and (4-16384)//65536 == -1


def cost():
    for count in (0, 2, 4, 6, 7):
        # The scalar h is shared only in the count-seven case.
        retained = 7-count
        sizes = [4*WARPS*(stride*count+retained) for stride in (33, 64, 65)]
        assert max(sizes) <= 32768
        print("Shared words, retained, shared bytes 33/64/65, warm waves and shuffles",
              count, retained, sizes, 2*count*ROWS*TILES, retained*ROWS*TILES)
    print("Full-square transfers before, after, removed", 18*SIZE, 7*SIZE, 11*SIZE)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule checks")
    assert WIDTH == 32 and PITCH == WIDTH*TILES and SIZE == PITCH*ROWS
    layouts()
    physical()
    tile_major()
    hazards()
    cost()
