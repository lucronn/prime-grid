"""Check common row maps against both original narrow column address traces."""

from collections import Counter


ROWS, WIDTH, PITCH = 512, 32, 4096
PLANE = ROWS*WIDTH
FIELDS, TILES = 11, PITCH//WIDTH


def row_map(row, bias):
    if not bias:
        return row
    flip = ((row >> 4) ^ (row >> 6)) & 1
    mapped = row ^ (160*flip)
    if bias == 7:
        mapped ^= (row & 16) << 2
    return mapped


def digit_map(i):
    return i ^ (5 if i & 2 else 0)


def column_lane(lane):
    return (lane & 239) | ((lane & 16) << 4) | ((lane & 256) >> 4)


def sectors(words):
    return len({word//8 for word in words})


def wide():
    """Compare the two original inside base splits to one base plus digit i."""
    for mask in (5, 2):
        seen = set()
        for warp in range(16):
            for half in (0, 16):
                for i in range(16):
                    words = []
                    for k in range(32):
                        lane = 32*warp+k
                        inside = half+lane%16+(lane//16)*PITCH
                        old_base = inside+(i & mask)*32*PITCH
                        address = inside+i*32*PITCH
                        assert address == old_base+(i & ~mask)*32*PITCH
                        seen.add(address)
                        words.append(address)
                    assert sectors(words) == 4
        assert len(seen) == PLANE


def columns(physical, digits, old_mask, mask, faults):
    """Replay a field plane. Each instruction uses one base and one immediate."""
    trace = [-1]*PLANE
    classes = []
    requests = 0
    for warp in range(16):
        signatures = set()
        for i in range(16):
            bases = []
            assert (digits[i] & mask) == (i & mask)
            immediate = (digits[i]-(i & mask))*32*WIDTH
            for j in range(32):
                lane = 32*warp+j
                outer = column_lane(lane)
                h = outer//256
                assert h == j//16
                row = outer//16 + 32*(i ^ (old_mask*h))
                outside = lane%16 + (outer//16)*WIDTH
                dynamic = (i & mask) ^ (mask*h)
                base = outside + dynamic*32*WIDTH
                bases.append(base)
                for half in (0, 16):
                    col = half+lane%16
                    address = half+base+immediate
                    assert address == physical[row]*WIDTH+col
                    assert trace[address] == -1
                    trace[address] = row*WIDTH+col
                    if mask == 2:
                        # Mutate only the split wing, preserving all other ports.
                        omitted = outside+(i ^ (2*h))*32*WIDTH
                        flipped = outside+(digits[i] ^ (2*(1-h)))*32*WIDTH
                        faults["digit omitted"] += address != half+omitted
                        faults["wrong half"] += address != half+flipped
            # Per-instruction translation cancels from the whole warp signature.
            signatures.add(tuple(base-bases[0] for base in bases))
            for half in (0, 16):
                touched = sectors(half+base+immediate for base in bases)
                assert touched == 4
                requests += touched
        classes.append(signatures)
    assert sorted(trace) == list(range(PLANE))
    return trace, classes, requests


def lower_bound(physical, inverse, forward, expected):
    """Use pairs of registers that exchange their h=1 logical rows."""
    checks = 0
    for warp in range(16):
        left = column_lane(32*warp)//16
        right = column_lane(32*warp+16)//16
        a = [physical[left+32*i] for i in range(16)]
        b = [physical[right+32*i] for i in range(16)]
        for i in range(16):
            other = i ^ 7
            if i < other:
                diffs = {x-y for x in (b[i ^ 5], b[i ^ 2]) for y in (a[i], a[other])}
                assert len(diffs) >= 3
                checks += 1
        assert (len(inverse[warp]), len(forward[warp])) == expected
        assert len(inverse[warp] | forward[warp]) == sum(expected)
    assert checks == 128


def carry(physical, trace, faults):
    """Check in-place lane ownership, root keys and logical parity/draw indices."""
    written = bytearray(PLANE)
    requests = 0
    for row, mapped in enumerate(physical):
        assert (row & 0x110) == (mapped & 0x110)  # sign and root half
        words = []
        for col in range(WIDTH):
            local = mapped*WIDTH+col
            assert trace[local] == row*WIDTH+col
            words.append(local)
            written[local] += 1
            # Tile offset t*32 adds the same displacement on both sides.
            index = row*PITCH+col
            assert index == (trace[local]//WIDTH)*PITCH+trace[local]%WIDTH
            faults["logical index permuted"] += index != mapped*PITCH+col
        assert sectors(words) == 4
        requests += 4
    assert all(count == 1 for count in written)
    return requests


def bootstrap(physical, trace, faults):
    """Compare every actual predecessor with the held high-half stores."""
    seen = set()
    cross = 0
    requests = 0
    for group in range(32):
        words = []
        for lane in range(32):
            current = 16*group+lane//2
            index = (current*PITCH-2+lane%2) % (ROWS*PITCH)
            row, col = divmod(index, PITCH)
            assert row == (current-1) % ROWS and col == PITCH-2+lane%2
            assert row//16 == (group-int(lane < 2)) % 32
            cross += row//16 != group
            local = physical[row]*WIDTH+col%WIDTH
            assert trace[local] == row*WIDTH+30+lane%2
            assert index == row*PITCH+(TILES-1)*WIDTH+local%WIDTH
            seen.add(local)
            words.append(local)
            faults["boot unpermuted"] += local != row*WIDTH+col%WIDTH
            faults["map before predecessor"] += physical[row] != (physical[current]-1) % ROWS
        assert sectors(words) == 16
        requests += 16
    assert len(seen)*FIELDS == 11264 and cross*FIELDS == 704
    return requests


def check(bias, masks, expected):
    physical = [row_map(row, bias) for row in range(ROWS)]
    digits = [digit_map(i) if bias else i for i in range(16)]
    assert sorted(physical) == list(range(ROWS))
    assert sorted(digits) == list(range(16))
    if bias:
        # The generator factors the two controlled row XORs separately.
        assert physical == [r ^ ((r & 64) >> 1)*5 ^ ((r & 16) << 1)*bias for r in range(ROWS)]
    twice = [physical[row] for row in physical]
    assert (twice == list(range(ROWS))) == (bias != 7)
    assert all(twice[twice[r]] == r for r in range(ROWS))

    faults = Counter()
    writes, inverse, stores = columns(physical, digits, 5, masks[0], faults)
    reads, forward, loads = columns(physical, digits, 2, masks[1], faults)
    assert writes == reads
    lower_bound(physical, inverse, forward, expected)
    middle = carry(physical, writes, faults)
    boot = bootstrap(physical, writes, faults)
    assert stores == loads == middle == 2048
    requests = FIELDS*((stores+loads+2*middle)*TILES+boot)
    assert requests == 11539968

    print("Row bias", bias, "bases", expected, "narrow sectors", requests)
    if bias:
        assert len(faults) == 5 and all(faults.values())
        print("Detected changes per plane or bootstrap field", dict(faults))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable address checks")
    wide()
    check(0, (5, 2), (4, 2))
    check(5, (0, 2), (1, 2))
    check(7, (2, 0), (2, 1))
