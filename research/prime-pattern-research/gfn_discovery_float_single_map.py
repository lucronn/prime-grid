"""Audit one 256-lane FP row against the existing paired middle, without a GPU."""

from functools import lru_cache
from pathlib import Path


SPAN = 512*16
TILE = 4*SPAN
SLOTS = 4096


def slot(stride, thread, digit):
    if stride == 256:
        m, low = divmod(thread, 16)
        return (digit//2)*512+32*m+2*(low ^ m)+(digit & 1)
    base = 512*(thread//32)+(thread//16)%2
    if stride == 16:
        return (base+2*(thread%16)) ^ (34*digit)
    assert stride == 1
    return (base+34*(thread%16)) ^ (2*digit)


def tag(address):
    """Decode by bit fields, independently of the three access formulas."""
    high = 2*(address >> 9)+(address & 1)
    middle = (address >> 5) & 15
    low = ((address >> 1) & 15) ^ middle
    return 256*high+16*middle+low


def owners(stride):
    # A warp's 64-bit instruction breaks into two aligned 128-byte requests.
    width = 2 if stride == 256 else 1
    request = 32//width
    result = {}
    for start in range(0, 256, request):
        for i in range(0, 16, width):
            banks = set()
            for thread in range(start, start+request):
                group, offset = divmod(thread, stride)
                first = slot(stride, thread, i)
                assert first % width == 0
                for k in range(width):
                    address = slot(stride, thread, i+k)
                    assert address == first+k and address not in result
                    assert tag(address) == (16*group+i+k)*stride+offset
                    result[address] = thread
                    banks.add(address % 32)
            assert len(banks) == 32
    assert sorted(result) == list(range(SLOTS))
    return result


def exchanges():
    lanes = {stride: owners(stride) for stride in (256, 16, 1)}
    previous = None
    contacts = []
    for src, dst in ((256, 16), (16, 1), (1, 16), (16, 256)):
        writers, readers = lanes[src], lanes[dst]
        if previous is not None:
            # The same lane overwrites its old cell after completing its read.
            assert previous == writers
        moved = sum(writers[a] != readers[a] for a in writers)
        cross = sum(writers[a]//32 != readers[a]//32 for a in writers)
        assert (cross == 0) == (1 in (src, dst))
        contacts.append((moved, cross))
        previous = readers
    assert contacts == [(3840, 3584), (3840, 0), (3840, 0), (3840, 3584)]
    print("16,384 transferred words, 1,024 conflict-free bank requests. Moved and cross-warp", contacts)


def global_index(physical, field, thread, digit):
    base = (thread//16*4+field)*SPAN+16*physical+thread%16
    return base+digit*16*TILE


def global_tags():
    # Tile number depends only on digit and thread//16. Its remainder
    # depends only on field, physical and thread%16. Prove both bijections.
    tiles = set()
    for thread in range(256):
        for digit in range(16):
            tile, low = divmod(global_index(0, 0, thread, digit), TILE)
            assert 16*tile+low == 256*digit+thread
            tiles.add(tile)
    assert tiles == set(range(256))
    inside = set()
    for field in range(4):
        for physical in range(512):
            for low in range(16):
                address = global_index(physical, field, low, 0)
                assert address == (field*512+physical)*16+low
                inside.add(address)
    assert inside == set(range(TILE))

    # In the old stride-256 transfer the row bit selects a half-warp.
    # For subsequent transfers it selects a 256-lane half of the block.
    for physical in range(512):
        even = physical & ~1
        bit = physical & 1
        natural = 16*(physical%32)+physical//32
        assert natural//16+32*(natural%16) == physical
        paired_natural = 16*(even%32)+even//32
        for thread in range(256):
            outer = 32*(thread//16)+16*bit+thread%16
            inner = 256*bit+thread
            old = outer//32*TILE+16*even+outer%32
            assert old == global_index(physical, 0, thread, 0)
            assert even+((outer//16)%2) == physical
            old_row = paired_natural+16*(inner//256)
            assert 16*old_row+(inner//16)%16 == 16*natural+thread//16
            assert 256*old_row+inner%256 == 256*natural+thread
    print("Packed read/write locations per direction", len(tiles)*len(inside),
          "matched root and terminal coordinates per field", 512*256)


def sector_cost():
    # In a 32-byte-aligned allocation only the low row bit affects the
    # address modulo 32. Check every warp and digit at both representatives.
    def sectors(addresses, size):
        return len({size*x//32 for x in addresses})

    for start in range(0, 256, 32):
        for digit in range(16):
            for physical in (0, 1):
                single = [global_index(physical, 0, start+j, digit) for j in range(32)]
                pair = [global_index(j//16, 0, start+j%16, digit) for j in range(32)]
                assert [sectors(pair, width) for width in (1, 2)] == [1, 2]
                assert [sectors(single, width) for width in (1, 2)] == [2, 2]
                # The two independent rows touch distinct bytes of the same high sectors.
                sibling = [global_index(physical ^ 1, 0, start+j, digit) for j in range(32)]
                assert not set(single).intersection(sibling) and sectors(single+sibling, 1) == 2
    # Twin roots at the first level are now uniform per warp. At the next
    # level consecutive half-warps still share one aligned pair of packets.
    for natural in range(512):
        for start in range(0, 256, 32):
            sub = 16*natural+start//16
            terminal = 256*natural+start
            assert sectors((sub, sub+1), 16) == 1
            assert sectors(range(terminal, terminal+32), 4) == 4
            reverse = 131072-terminal-32
            assert sectors(range(reverse, reverse+32), 4) == 4
    requests = 4*512*8*16
    assert requests == 262144
    print("Four fields, low sectors per direction", 2*requests, "high sectors", requests, "to", 2*requests)
    print("Data requests read + write MiB before caching", 2*3*requests*32//2**20, "to", 2*4*requests*32//2**20)


def packing_floor():
    """Exhaust small layouts in units of 16 bytes, allowing half-empty sectors."""
    for rows, columns in ((1, 2), (1, 3), (2, 2), (2, 3)):
        cells = rows*columns

        @lru_cache(maxsize=None)
        def cost(remaining):
            if not any(remaining):
                return 0
            i = next(k for k, count in enumerate(remaining) if count)
            pending = list(remaining)
            pending[i] -= 1
            best = 2+cost(tuple(pending))
            for j, count in enumerate(pending):
                if not count:
                    continue
                pending[j] -= 1
                charge = 2 + (i//columns != j//columns) + (i%columns != j%columns)
                best = min(best, charge+cost(tuple(pending)))
                pending[j] += 1
            return best

        assert cost((3,)*cells) == (7*cells+1)//2
        # With two row owners merged, two cells in the same column
        # become one six-unit cell and can use three pure sectors.
        assert cost((6,)*columns) == 6*columns
        cost.cache_clear()
    cells = 4*512*256
    assert (7*cells//2)*32 == 56*2**20
    print("Single-row lower bound in sectors per written and reread image", 7*cells//2)


def controls():
    # A partial wait cannot synchronize the outer exchange. Two concurrent
    # integer rows also need distinct 256-lane barriers or one 512-lane barrier.
    assert 16384+2*17408 == 51200
    assert slot(256, 0, 0) == slot(16, 0, 0)
    assert slot(256, 32, 0) == slot(16, 0, 2)
    # The 512-lane address formula dropped unchanged into a 256-lane
    # group still routes half the writes beyond the new scratch allocation.
    outside = sum((t//16)%2 for t in range(256))*16
    assert outside == 2048
    # Scalarizing a two-word h packet loses half the banks in every warp.
    for first in range(0, 256, 32):
        for digit in range(16):
            assert len({slot(256, t, digit)%32 for t in range(first, first+32)}) == 16
    # Removing the XOR while keeping stride 1 leaves only the two h banks.
    plain = {(512*(t//32)+32*(t%16)+(t//16)%2)%32 for t in range(32)}
    assert plain == {0, 1}
    print("Damage controls: cross-warp witness, old map outside", outside,
          "scalar banks 16/32, no-XOR banks 2/32")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable mapping checks")
    source = "".join(Path(__file__).with_name("gfn_discovery_float_pack.h").read_text().split())
    assert "returnrow_bit*4096+(h/2)*512+m*32+(l^m)*2+(h&1);" in source
    exchanges()
    global_tags()
    sector_cost()
    packing_floor()
    controls()
