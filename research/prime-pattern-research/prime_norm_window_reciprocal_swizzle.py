"""Address and sector replay for aligned reciprocal transforms and fused output."""

W = 4096
ROWS = 1014
M = W*ROWS
N = W*W
WARP = 32


def digits(a, b):
    return ((a//4)*W+b)*4+a%4


def slab(q, v, b, block):
    """One word per (q,v,b). block=1 at entry and 4 or 8 after height."""
    return (((q*512+b//8)*(512//block)+v//block)*8+b%8)*block+v%block


def sectors(indices, width=4):
    return len({i*width//32 for i in indices})


def height():
    # Every 8-v group covers all 512 outer indices before its eight s slices.
    for v in range(8):
        sites = []
        for tid in range(v, 1024, 8):
            first = (tid//32)*8+2*((tid//8)%4)
            sites.extend(first+256*h+offset for h in (0, 1) for offset in (0, 1))
        assert sorted(sites) == list(range(512))
    for q, v0, b0 in ((0, 0, 0), (3, 144, 2056), (7, 504, 4088)):
        # Entry writes a warp of four frequencies by eight adjacent columns.
        base = slab(q, v0, b0, 1)
        for j in (0, 4):
            stores = [slab(q, v0+j+t//8, b0+t%8, 1) for t in range(32)]
            assert stores == list(range(base+8*j, base+8*j+32))
        reads = []
        writes = [[], []]
        for t in range(32):
            v = v0+t%8
            b = b0+2*(t//8)
            pos = slab(q, v, b, 1)
            assert pos%2 == 0 and slab(q, v, b+1, 1) == pos+1
            reads.extend((pos, pos+1))
            for offset in (0, 1):
                writes[offset].append(slab(q, v, b+offset, 8))
        assert sorted(reads) == sorted(writes[0]+writes[1]) == list(range(base, base+64))
        assert sectors(reads) == 8 and all(sectors(w) == 4 for w in writes)
    # The old four-v output needs the adjacent column to fill each sector.
    for b0 in range(0, 8, 2):
        for v0 in range(0, 512, 32):
            old = [slab(0, v0+t, b0, 4) for t in range(32)]
            pair = [slab(0, v0+4*(t//8)+t%4, b0+(t//4)%2, 4) for t in range(32)]
            new = [slab(0, v0+t, b0, 8) for t in range(32)]
            assert (sectors(old), sectors(pair), sectors(new)) == (8, 4, 4)
    print("height read and two store sectors 8,4,4; terminal 4-v single/pair, 8-v single 8,4,4")


def terminal_index(d, q):
    return 8*d+(q ^ ((d//4)%8))


def terminal():
    # The last binary exchange writes q within d. A subsequent width
    # octet reads a fixed q from all d and emits natural rows 512*t+d.
    scratch = [None]*W
    for start in range(0, 512, WARP):
        for k in range(8):
            writes, reads, rows = [], [], []
            for tid in range(start, start+WARP):
                d, q = tid//8+64*k, tid%8
                index = terminal_index(d, q)
                assert scratch[index] is None
                scratch[index] = (d, q)
                writes.append(index)
                reads.append(terminal_index(tid, k))
                rows.append(512*k+tid)
            for access in (writes, reads, rows):
                assert len({index%32 for index in access}) == 32
    assert all(scratch[terminal_index(d, q)] == (d, q) for d in range(512) for q in range(8))
    lifted = [a+ROWS*j for a in range(ROWS) for j in range(4)]
    assert sorted(lifted) == list(range(4*ROWS))
    for top in (0, 1):
        live = 2*(2*M+top)-1
        for b in (0, 1, W-2, W-1):
            active = [a for a in lifted if a*W+b < live]
            if top and b == 0:
                active.append(4*ROWS)
            assert sorted(active) == list(range((live-1-b)//W+1))
        assert N-live == (163_839 if top else 163_841)


def output():
    # A tag is the logical row supplying a given store. Upper tags at
    # lanes 0 and 1 of each warp travel through the consumed p,r slots.
    edge = {a: ROWS+a for a in range(ROWS) if a%32 < 2}
    assert len(edge) == 64
    seen = []
    optimized = naive = reversed_rows = 0
    for start in range(0, 1024, WARP):
        lower, upper = [], []
        active = range(start, min(start+WARP, ROWS))
        plain = sectors([digits(a, 0) for a in active], 8)
        naive += plain+sectors([digits(ROWS+a, 0) for a in active], 8)
        reversed_rows += plain+sectors([digits(2*ROWS-1-a, 0) for a in active], 8)
        for a in range(start, start+WARP):
            if a < ROWS+2:
                tag = a if a < ROWS else edge[a-ROWS]
                assert tag == a
                lower.append(digits(a, 0))
                seen.append(tag)
            if a < ROWS-2:
                tag = ROWS+start+(a+2)%32 if a%32 < 30 else edge[a+2]
                assert tag == ROWS+a+2
                upper.append(digits(ROWS+a+2, 0))
                seen.append(tag)
        optimized += sectors(lower, 8)+sectors(upper, 8)
    assert sorted(seen) == list(range(2*ROWS))
    assert (naive, reversed_rows, optimized) == (539, 508, 507)
    print("sectors per b on output: naive, upper reversed, shifted", naive, reversed_rows, optimized)


def entry():
    # These warps cover one entire b octet. Other groups translate it
    # by 32 words in every four-row packet, preserving all alignments.
    normal = reverse = 0
    for first in range(0, 2*ROWS, 4):
        indices, flipped = [], []
        for tid in range(32):
            a, b = first+tid//8, tid%8
            indices.append(digits(a, b))
            alt = a if a < ROWS else 3*ROWS-1-a
            flipped.append(digits(alt, b))
        assert sorted(indices) == list(range(first*W, first*W+32))
        normal += sectors(indices, 8)
        reverse += sectors(flipped, 8)
    assert digits(2*ROWS, 0) == 2*M
    assert digits(2*ROWS-1, W-1) == 2*M-1
    assert normal == 8*507 and reverse == 8*(507+254)
    print("entry sectors per b octet: aligned, upper reversed", normal, reverse)


def traffic():
    assert 2*M+1 <= N//2
    # No duplicated boundary columns or additional state transfers.
    for top in (0, 1):
        n = 2*M+top
        logical = 2*8*n+3*4*N*4
        sector_bytes = 48*N+32*2*((n+3)//4)
        print("top, digits, logical bytes, full sectors in bytes", top, n, logical, sector_bytes)
    print("per extra terminal column: bytes, transform products", 3*W*4, 3*18_433)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    height()
    terminal()
    output()
    entry()
    traffic()
