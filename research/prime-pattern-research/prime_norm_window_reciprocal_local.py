"""A reciprocal square with redundant digits and a four-site carry rule."""

from collections import Counter
from functools import lru_cache
from math import ceil
from random import Random

import prime_norm_window_reciprocal_phase as phase
from prime_norm_window_reciprocal_phase import B, H, M, N, PAD, Q, RAW, TAPS, U


SPILL = TAPS + 1
HALO = 3


def centered(x):
    quotient, low = divmod(x+H, B)
    return low-H, quotient


def pieces(x):
    """Two balanced residues followed by a signed high limb."""
    assert abs(x) < 2**84
    low, rest = centered(x)
    mid, high = centered(rest)
    assert abs(high) <= 4096
    return low, mid, high


def diagonal(parts, i):
    return parts[i][0] + parts[i-1][1] + parts[i-2][2]


def emit(window):
    """The last digit uses the previous three coefficients."""
    parts = [pieces(x) for x in window]
    _, prev = centered(diagonal(parts, 2))
    digit, current = centered(diagonal(parts, 3))
    assert abs(prev) <= 1 and abs(current) <= 1
    return digit+prev


def outgoing(tail, defect=None):
    # The first three terms belong to the last in-range sites.
    assert len(tail) == HALO + SPILL
    parts = [pieces(x) for x in tail] + [(0, 0, 0)]*2
    _, q = centered(diagonal(parts, 2))
    if defect == "quotient":
        q = 0
    if defect == "high":
        parts[2] = (*parts[2][:2], 0)
    result = [diagonal(parts, i) for i in range(HALO, len(parts))]
    result[0] += q
    assert max(map(abs, result)) <= B+4097
    return result


def raw_reads(m, tile):
    """Per-row loads, including the first tile's second interval at the seam."""
    tiles = ceil(m/tile)
    gap = max(0, m-tile)
    # Two rows have 62 predecessors, the other two have five. All
    # intervals use the next raw value, even at the right endpoint.
    reads = 4*m
    for width in (62, 5):
        reads += 2*(1 + (tiles-1)*(width+1) + min(gap, width+1))
    return reads


def local_fold(raw, m, u, factor, shift, tile=256, defect=None):
    """Direct model of independent paired tiles, including every raw halo."""
    if m < 121 or tile < 121 or len(raw) != 4*m+1 or not 0 <= shift <= 5:
        raise ValueError("unsupported fold")
    divisor = 1 << (2*shift)
    assert raw[0] % divisor == 0 and 0 <= raw[-1] < divisor
    taps = phase.limbs(u)
    assert len(taps) <= TAPS and factor in (1, 3, 6)
    result = [0]*(2*m)
    reads = 0
    products = 0
    for start in range(0, m, tile):
        stop = min(m, start+tile)
        # Cache only within this tile. The terminal lookup unshifts the
        # preceding coefficient even though the unshifted top is zero.
        @lru_cache(None)
        def fetch(r, i):
            if defect == "top" and r == 3 and i == m:
                return 0
            return raw[r*m+i]

        @lru_cache(None)
        def short(r, i):
            out = 0
            for k in range(3):
                j = i-k
                if 0 <= j < m:
                    a = fetch(r, j)//divisor + (fetch(r, j+1) % divisor)*(B//divisor)
                    if k < 2:
                        out += (a >> (36*k)) % B
                    else:
                        out += a >> 72
            assert abs(out) < 3*B
            return out

        def folded(i, upper):
            nonlocal products
            inner, outer, subtract = (2, 3, 0) if upper else (1, 0, 3)
            support = range(max(0, i-m-1), min(len(taps), i+1))
            products += len(support)
            product = sum(taps[j]*short(outer, i-j) for j in support)
            return factor*(short(inner, i)-short(subtract, i)-product)

        lower = [folded(i, False) if i >= 0 else 0 for i in range(start-HALO, stop)]
        upper = [folded(i, True) if i >= 0 else 0 for i in range(start-HALO, stop)]
        if not start:
            seam = [folded(i, False) for i in range(m-HALO, m+SPILL)]
            last = [folded(i, True) for i in range(m-HALO, m+SPILL)]
            k = outgoing(last, defect)
            if defect != "seam":
                phase.add(upper, 0, seam, 1)
            phase.add(lower, HALO, k, -1)
            phase.add(upper, HALO, phase.convolve(k, taps), -1)
        for block, coeffs in enumerate((lower, upper)):
            for i in range(stop-start):
                result[block*m+start+i] = emit(coeffs[i:i+4])
        reads += fetch.cache_info().misses
        fetch.cache_clear()
        short.cache_clear()
    assert all(-H-1 <= x <= H for x in result)
    assert reads <= raw_reads(m, tile)
    if len(taps) == TAPS:
        assert reads == raw_reads(m, tile)
    assert products == 2*(m+2+HALO*ceil(m/tile))*len(taps)
    return result, reads


def shifted(row, s):
    # In phase zero the two extra endpoints are legal as stored.
    return phase.recode(row+[0], s) if s else row+[0]


def check_lifts():
    rng = Random(20480512)
    trials = missed = 0
    for length in (3, 4, 63, 121, 514):
        for _ in range(37):
            raw = [rng.randrange(-2**84+1, 2**84) for _ in range(length+SPILL)]
            for i in range(3):
                raw[i] = rng.choice((-H-1, -H, H-1, H, B, -B, 2**83, 1-2**83))
            padded = [0]*3 + raw
            digits = [emit(padded[i:i+4]) for i in range(length)]
            k = outgoing(raw[length-3:])
            assert phase.value(raw) == phase.value(digits) + phase.value(k)*B**length
            missed += k != outgoing(raw[length-3:], "quotient")
            trials += 1
    print("arbitrary signed rows and lost quotients", trials, missed)
    assert missed


def replay():
    rng = Random(5122048)
    stats = Counter()
    for m in (121, 257, 513):
        length = B**m
        modulus = length**2 + U*length + 1
        rows = [[-H-1, H]*m, [H, -H-1]*m,
                [rng.randrange(-H-1, H+1) for _ in range(2*m)]]
        for row in rows:
            x = phase.value(row)
            estimates = phase.histogram(row+[0])
            for s in range(6):
                z = shifted(row, s)
                assert sum(d*d for d in z) <= estimates[s] and phase.value(z) == x << s
                raw = phase.convolve(z, z)
                assert max(map(abs, raw)) < Q
                for factor in (1, 3, 6):
                    out, reads = local_fold(raw, m, U, factor, s)
                    same, _ = local_fold(raw, m, U, factor, s, m)
                    assert out == same and abs(phase.value(out))*1000 < 501*length**2
                    assert (phase.value(out)*length - factor*x*x) % modulus == 0
                    assert min(phase.histogram(out+[0]))*N < Q*(len(out)+1)
                    if m >= 256+63:
                        assert reads == 4*m+4+138*ceil(m/256)
                    stats["folds"] += 1
                    if m == 121 and factor == 6:
                        for defect in ("high", "quotient", "seam", "top"):
                            broken, _ = local_fold(raw, m, U, factor, s, defect=defect)
                            stats[defect] += (phase.value(broken)-phase.value(out)) % modulus != 0
    assert all(stats[tag] for tag in ("high", "seam", "top"))
    print("exact folds and rejected alterations", dict(stats))


def quotient_example():
    # The original dense rows missed this carry. A single nonzero
    # digit in the last position gives a counterexample at factor six.
    m = 121
    length = B**m
    modulus = length**2+U*length+1
    row = [0]*(2*m-1) + [H//3]
    raw = phase.convolve(row+[0], row+[0])
    good, _ = local_fold(raw, m, U, 6, 0)
    bad, _ = local_fold(raw, m, U, 6, 0, defect="quotient")
    assert (phase.value(good)*length - 6*phase.value(row)**2) % modulus == 0
    assert (phase.value(bad)-phase.value(good)) % modulus == length**2
    print("omitted quotient changes sparse square by L^2 modulo candidate")


def chains():
    rng = Random(166096404)
    counts = Counter()
    for m, u, base in ((121, 3, 3), (121, U, 6), (257, U, 3)):
        length = B**m
        modulus = length**2+u*length+1
        row = [rng.randrange(-H-1, H+1) for _ in range(2*m)]
        x = phase.value(row)*pow(length, -1, modulus) % modulus
        for bit in "011010011101":
            scores = phase.histogram(row+[0])
            s = min(range(6), key=scores.__getitem__)
            z = shifted(row, s)
            assert sum(d*d for d in z) <= scores[s]
            assert scores[s]*N < Q*len(z)
            raw = phase.convolve(z, z)
            scale = base if bit == "1" else 1
            row, _ = local_fold(raw, m, u, scale, s, tile=128)
            x = x*x*scale % modulus
            represented = phase.value(row)
            assert (represented - x*length) % modulus == 0
            assert (represented == -length) == (x == modulus-1)
            counts[s] += 1
    print("successive squares by chosen shift", sorted(counts.items()), "total", sum(counts.values()))


def staged_bytes(tile, slot):
    """Retile the reference fold, keeping its 4096-digit histogram groups."""
    groups = ceil(N/4096)
    tiles = ceil((M+SPILL)/tile)
    # The last tile starts inside the m raw positions at all tested widths.
    assert (tiles-1)*tile < M
    reads = 4*(M+1) + 1 + 2*(60+3)*(tiles-1)
    raw = slot*(RAW+reads)
    folded = 2*12*2*(M+SPILL)
    centered_bytes = 8*(5*N-2+groups-1)
    constants = 4*(1+groups+tiles) + 8*(TAPS*(tiles+3)+2*60)
    return 4*24*PAD + 2*256*4*groups + 2*ceil(N/8) + raw + folded + centered_bytes + constants


def traffic():
    # Two output rows share one histogram. Recode the following input
    # in groups of 4096 limbs, reading one extra predecessor per group.
    spectral = 2*12*PAD
    groups = ceil(N/4096)
    assert SPILL == 59
    assert 12*(3*TAPS*B**2+8*B) + TAPS*(B+4097)*B < 2**84
    assert staged_bytes(4096, 16) == 3002820140
    assert staged_bytes(4096, 12) == 3002820140 - 4*(RAW+18597037)
    print("paired tile accounting")
    for tile in (128, 256, 512, 4096):
        tiles = ceil(M/tile)
        reads = raw_reads(M, tile)
        assert reads == 4*M + 4 + 138*tiles
        histograms = 2*256*4*tiles
        parity = 2*ceil(N/8)
        centered_bytes = 8*(4*M + groups-1)
        constants = 4*(1+groups+tiles) + 8*TAPS*tiles
        taps = 2*(M+2+3*tiles)*TAPS + 61*TAPS
        for slot in (16, 12):
            raw_bytes = slot*(RAW+reads)
            total = 4*spectral + raw_bytes + centered_bytes + constants + parity + histograms
            prior = staged_bytes(tile, slot)
            print(tile, "slot", slot, "raw reads", reads, "products", taps, "bytes", total,
                  "matched bytes", prior, "saving", 1-total/prior,
                  "saving vs 4096", 1-total/staged_bytes(4096, slot), "ms for 4/3/2 passes",
                  *((total-j*spectral)/320000000 for j in range(3)))
            assert total < prior


if __name__ == "__main__":
    check_lifts()
    replay()
    quotient_example()
    chains()
    traffic()
