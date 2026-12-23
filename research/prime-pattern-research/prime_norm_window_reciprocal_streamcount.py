"""Source-level transfer counts for fused scalar recovery at fixed shift zero."""

from math import ceil


M = 4_613_789
N = 2*M
LIVE = 2*N-1
PAD = 18 << 20
PRODUCT = 2_113_929_217 * 2_095_054_849 * 4_076_863_489
CUT = PRODUCT // (2*((1 << 35)+1)**2)
EDGES = 2*121*32  # one write and one read of each long4


def intervals(m, taps, a, b):
    """One load per distinct live coefficient in each row of a tile or seam."""
    for row, halo in enumerate((taps+4, 5, 5, taps+4)):
        start = row*m+max(0, a-halo)
        stop = min(row*m+b, 4*m-1)
        yield start, stop


def parity_reads(start, stop):
    """Only even indices inside the middle ambiguity interval need source digits."""
    low = max(start, CUT)
    high = min(stop, LIVE-CUT)
    return max(0, (high+1)//2-(low+1)//2)


def controls():
    assert (CUT, LIVE-CUT-1) == (7_646_845, 10_808_309)
    checks = 0
    for tile in (253, 509):
        for taps in (10, 58):
            for m in (121, tile, tile+1, 2*tile+2):
                for a in [*range(0, m, tile), m]:
                    b = min(m, a+tile)
                    # Expand balanced carry, diagonal shortening, and short
                    # convolution dependencies directly. The seam runs past m.
                    end = b if a < m else m+59
                    needed = {i-d for i in range(a-3, end) for d in range(3)}
                    outer = {i-j for i in needed for j in range(taps)}
                    exact = {r*m+i for r, sites in enumerate((outer, needed, needed, outer))
                             for i in sites if 0 <= i < m and r*m+i < 4*m-1}
                    found = {k for left, right in intervals(m, taps, a, b)
                             for k in range(left, right)}
                    assert found == exact and 4*m-1 not in found
                    checks += 1
    for center in (CUT, 2*M, LIVE-CUT):
        for left in range(center-8, center+8):
            for right in range(left, center+9):
                exact = sum(k % 2 == 0 and CUT <= k < LIVE-CUT for k in range(left, right))
                assert exact == parity_reads(left, right)
                checks += 1
    print("reduced and endpoint comparisons", checks)


def count(tile, taps):
    groups = ceil(M/tile)
    live_reads = source_digits = 0
    for a in range(0, M, tile):
        for left, right in intervals(M, taps, a, min(M, a+tile)):
            live_reads += right-left
            source_digits += parity_reads(left, right)
    seam = list(intervals(M, taps, M, M))
    boundary = sum(b-a for a, b in seam)
    boundary_digits = sum(parity_reads(a, b) for a, b in seam)
    assert boundary == 2*taps+17 and boundary_digits == 2
    live_reads += boundary
    source_digits += boundary_digits
    assert live_reads == 4*M+(2*taps+18)*groups-2
    assert source_digits == {253: 1_611_972, 509: 1_596_262}[tile]

    # Three scalar transforms, input once per field, one final output.
    # Excludes root tables, constants, status flags, spills and host copies.
    fixed = 3*(20*PAD+8*N)+8*N+EDGES
    padding = PAD-LIVE
    triples = live_reads+padding
    streamed = fixed+12*triples+8*source_digits
    parity = parity_reads(0, LIVE)
    assert parity == 1_580_732 and padding == 419_213
    lift = fixed+12*PAD+8*parity
    # Charge a matched zero-lookahead split and the published 253-site
    # version with two padded outputs and a full extra word per row.
    matched = lift+12*(LIVE+live_reads)
    published = lift+12*(LIVE+2+4*M+4+138*ceil(M/253))
    assert published == 2_140_014_868
    assert matched-streamed == 24*LIVE-8*(source_digits-parity)
    print(f"tile {tile}, taps {taps}, groups {groups}, last {M % tile}, "
          f"live {live_reads}, seam {boundary}, triples {triples}, parity {source_digits}")
    print(f"  streamed {streamed} B, {streamed/320e6:.6f} ms, "
          f"extra live lifts {(live_reads-LIVE)/LIVE:.5%}")
    for label, total in (("published", published), ("matched", matched)):
        print(f"  {label} {total} B, saved {1-streamed/total:.5%}, "
              f"ratio {total/streamed:.6f}, margin {(total-streamed)/320e6:.6f} ms")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for transfer checks")
    controls()
    for size in (253, 509):
        for width in (10, 58):
            count(size, width)
