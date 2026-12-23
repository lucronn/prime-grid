"""Independent warp and signed-range replay for a six-instruction byte tile."""
from collections import Counter
from math import gcd
from operator import index
from random import Random

from gfn_discovery_byte_projection import physical_forward, root, staged
from gfn_discovery_parity_check import output_limit
from gfn_skip_layers import layers


R = 1 << 32
HALF = R // 2
LANES = range(32)
ZERO = [(0, 0)] * 32


def mma(inputs, weights, seed):
    """m8n8k16.row.col.s32.u8.s8.s32, one 4-byte operand register per lane."""
    # For A the four neighboring lanes supply one row. For B those
    # same four lanes supply one column. D has two columns per lane.
    rows = [sum(inputs[base:base+4], ()) for base in range(0, 32, 4)]
    cols = [sum(weights[base:base+4], ()) for base in range(0, 32, 4)]
    result = []
    for lane in LANES:
        g, t = divmod(lane, 4)
        pair = []
        for digit in (0, 1):
            column = cols[2*t+digit]
            dot = sum(x*w for x, w in zip(rows[g], column, strict=True))
            value = seed[lane][digit]+dot
            assert -HALF <= value < HALF
            pair.append(value)
        result.append(tuple(pair))
    return result


def pack(pair):
    chunk = pair[0]+256*pair[1]
    assert -HALF <= chunk < HALF
    return chunk


def multiplier(q, unit):
    w = unit % q
    if w > q//2:
        w -= q
    t, remainder = divmod(w*R, q)
    t += 2*remainder > q
    assert 2*abs(w*R-q*t) < q and abs(t) < HALF
    return w, t


def reduce_pair(q, factor, low, high):
    w, t = factor
    wide = high*t+HALF
    assert -(1 << 63) <= wide < 1 << 63
    correction = wide >> 32
    partial = (low+high*w) % R
    signed = ((partial-q*correction+HALF) % R)-HALF
    assert signed == low+high*w-q*correction
    return signed


def advance(q, magnitude):
    # If t is the nearest reciprocal, |Rw-qt| <= floor(q/2).
    # The rounded high product adds at most q/2 more error.
    return magnitude+(q*HALF+(q//2)*magnitude)//R


def certificate(q, inverse, weights, columns, matrix, unit, counts):
    """Expand all byte coefficients without executing the warp instructions."""
    limit = output_limit(q) if inverse else layers(q, False)[5]
    extrema = []
    caps = []
    for output, row in enumerate(matrix):
        t, branch = divmod(output, 2)
        real, imag = [], []
        for part, first in enumerate((0, 2+2*branch)):
            for j in range(16):
                p, h = (pack((weights[k][2*t][j], weights[k][2*t+1][j]))
                        for k in (first, first+1))
                if inverse and branch:
                    p, h = h, -p
                word = columns[part][j//4]
                expected = row[word]*256**(j%4)
                if not inverse and branch and t >= 2:
                    expected = -expected
                assert (p+unit*h-expected) % q == 0
                real.append(p)
                imag.append(h)
                counts["coefficients"] += 1

        # Independent unsigned bytes maximize a linear form by setting
        # each positive coefficient's byte to 255 and the others to zero.
        bound = 0
        for coefficients in (real, imag):
            for sign in (-1, 1):
                total = 255*sum(max(0, sign*c) for c in coefficients)
                bound = max(bound, total)
                values = [0]*8
                for j, c in enumerate(coefficients):
                    if sign*c > 0:
                        word = columns[j//16][(j//4)%4]
                        values[word] |= 255 << (8*(j%4))
                extrema.append(values)
        decoded = advance(q, bound)
        final = decoded if inverse else advance(q, advance(q, decoded))
        assert final <= limit < HALF, (q, inverse, output, bound, final, limit)
        caps.append(decoded)
        counts["cap_checks"] += 1

        factor = multiplier(q, -unit if inverse and branch else unit)
        tie = HALF//gcd(factor[1], R)
        trials = {-bound, -1, 0, 1, bound}
        if tie <= bound:
            trials.update((-tie, tie))
        for high in trials:
            for low in (-bound, bound):
                actual = reduce_pair(q, factor, low, high)
                assert abs(actual) <= decoded and (actual-low-high*factor[0]) % q == 0
                counts["scalar_boundary_checks"] += 1
    return caps, extrema


def tiles(q, inverse, extrema):
    yield [[word]*8 for word in (0, 1, R-1, HALF-1, HALF, 0x80808080, 2*q, 3*q)]
    for j in range(4):
        yield [[int(i == k) << (8*j) for i in range(8)] for k in range(8)]
    for first in range(0, len(extrema), 8):
        yield extrema[first:first+8]
    rng = Random(2*q+int(inverse))
    for _ in range(3):
        yield [[rng.getrandbits(32) for _ in range(8)] for _ in range(8)]


def verify(q, inverse, weights):
    """Return additive counts for six successive [8][16] signed-byte matrices.

    Each tile has 64 outputs. corrupt_outputs counts wrong B results
    when a finished A accumulator replaces the saved common seed.
    coefficients counts all 256 raw byte congruences per field/direction.
    cap_checks counts output envelopes, scalar_boundary_checks their probes.
    """
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    q = index(q)
    weights = [[[index(x) for x in column] for column in panel] for panel in weights]
    assert len(weights) == 6 and all(len(panel) == 8 for panel in weights)
    assert all(len(column) == 16 and all(-128 <= x < 128 for x in column)
               for panel in weights for column in panel)
    rho = root(q, 16)
    unit = pow(rho, 4, q)
    assert unit*unit % q == q-1
    matrix = staged(q, rho) if inverse else physical_forward(q, rho)
    columns = ((0, 1, 2, 3), (4, 5, 6, 7)) if inverse else ((0, 1, 4, 5), (2, 3, 6, 7))
    counts = Counter()
    caps, extrema = certificate(q, inverse, weights, columns, matrix, unit, counts)
    panels = [[tuple(panel[lane//4][4*(lane%4):4*(lane%4)+4]) for lane in LANES]
              for panel in weights]
    positive = multiplier(q, unit)
    other = multiplier(q, -unit) if inverse else positive
    for data in tiles(q, inverse, extrema):
        inputs = [[tuple(data[lane//4][order[lane%4]].to_bytes(4, "little"))
                   for lane in LANES] for order in columns]
        common = [mma(inputs[0], panels[k], ZERO) for k in (0, 1)]
        first = [mma(inputs[1], panels[k+2], common[k]) for k in (0, 1)]
        second = [mma(inputs[1], panels[k+4], common[k]) for k in (0, 1)]
        damaged = [mma(inputs[1], panels[k+4], first[k]) for k in (0, 1)]
        counts["tiles"] += 1
        for lane in LANES:
            g, t = divmod(lane, 4)
            a = reduce_pair(q, positive, pack(first[0][lane]), pack(first[1][lane]))
            lo, hi = (1, 0) if inverse else (0, 1)
            b = reduce_pair(q, other, pack(second[lo][lane]), pack(second[hi][lane]))
            assert abs(a) <= caps[2*t] and abs(b) <= caps[2*t+1]
            for branch, result in enumerate((a, b)):
                row = matrix[2*t+branch]
                direct = sum(x*y for x, y in zip(data[g], row, strict=True))
                if not inverse and branch and t >= 2:
                    direct = -direct
                assert (result-direct) % q == 0
                counts["outputs"] += 1
            wrong = pack(damaged[lo][lane])+other[0]*pack(damaged[hi][lane])
            counts["corrupt_outputs"] += (wrong-b) % q != 0
    assert counts["corrupt_outputs"] >= 16*4
    return counts
