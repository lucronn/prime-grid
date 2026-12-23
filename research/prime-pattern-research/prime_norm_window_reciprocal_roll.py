"""Replay a rolling post-inverse, signed CRT and paired 40-bit fold."""

from collections import Counter
from random import Random

from prime_norm_window_reciprocal_sixteenfold import (
    B, H, U, convolve, corrected_rows, limbs, pieces, value,
)
from prime_norm_window_reciprocal_sixteenjitter import FIELDS, Q, recode, table


W = 4096
ROWS = 1014
P0, P1, P2 = sorted(FIELDS)
SCALE = (1 << 24)*pow(1 << 32, -3, Q) % Q
INV0 = pow(SCALE, -1, P0)
INV1 = pow(SCALE*P0, -1, P1)
INV2 = pow(SCALE*P0*P1, -1, P2)
DIV1 = pow(P0, -1, P1)
DIV2 = pow(P0*P1, -1, P2)
MASK32 = 2**32-1
ZERO = (0, 0, 0)


def lift(triple):
    """Reconstruct one signed coefficient from unnormalized inverse outputs."""
    x, y, z = triple
    first = x*INV0 % P0
    second = (y*INV1-first*DIV1) % P1
    pair = first+P0*second
    third = (z*INV2-pair*DIV2) % P2
    full = pair+P0*P1*third
    return full-Q if full > Q//2 else full


def pack(w, v):
    for x in (w, v):
        assert -(1 << 31) <= x < 2*B+(1 << 31)
    high = (w >> 32 & 2047) | ((v >> 32 & 2047) << 11)
    return w & MASK32, v & MASK32, high


def unpack(pair):
    x, y, high = pair
    wh = ((high & 2047) ^ 1024)-1024
    vh = ((high >> 11) ^ 1024)-1024
    return x+(wh << 32), y+(vh << 32)


def folded(stream, taps, factor, counts, at_origin=False):
    """A lane starts at -13, warms the two inner shifts at -5 and emits at -3."""
    pending = [0]*4
    high = [0]*4
    short = [0]*4
    history = [ZERO]*8
    carry = 0
    for offset, raw in enumerate(stream, 0 if at_origin else -13):
        for j, shift in enumerate((16, 12, 12, 8)):
            if offset < -5 and j in (1, 2):
                continue
            x = raw[j] << shift
            mid = x >> 40 & (B-1)
            short[j] = (x & (B-1))+pending[j]
            if j == 3:
                nibble = (mid & 15)+(high[j] & 15)
                v4 = (short[j] >> 4)-carry+(nibble << 36)
                counts["nibble carries"] += carry
                carry = nibble >> 4
            pending[j], high[j] = mid+high[j], x >> 80
        w, inner1, inner2, v = short
        if offset >= -3:
            lower = inner1-v4-taps[0]*w
            upper = inner2-16*w-taps[0]*v
            for tap, pair in zip(taps[1:], history, strict=True):
                old_w, old_v = unpack(pair)
                lower -= tap*old_w
                upper -= tap*old_v
            counts["taps"] += 18
            yield factor*lower, factor*upper
        history = [pack(w, v)]+history[:7]


def advance(state, y, threshold):
    """Interleave balanced splitting, a three-term diagonal and jitter."""
    pending, old_high, old_shift = state
    assert abs(y) < 2**90
    high, rem = divmod(y+(B+1)*H, B*B)
    mid, low = divmod(rem, B)
    diagonal = low-H+pending
    shift = (diagonal+threshold) >> 40
    assert abs(high) <= 1024 and abs(diagonal) <= B+1024
    assert abs(shift) <= 1
    return (mid-H+old_high, high, shift), diagonal, diagonal-B*shift+old_shift


def seam(tail, top_square, taps, square_taps, factor, theta, counts):
    """Finish both ends from the extra lane of the wrapping strip."""
    lower, upper = zip(*folded(tail+[(0,)*4]*10, taps, factor, counts))
    assert len(lower) == len(upper) == 13
    m = len(theta)//2
    seed = state = ZERO
    for j in range(3):
        seed, _, _ = advance(seed, lower[j], theta[m-1] if j == 2 else H)
        state, diagonal, _ = advance(state, upper[j], theta[-1] if j == 2 else H)
    balanced_shift = (diagonal+H) >> 40
    jitter_shift = state[2]
    k = []
    for y in upper[3:]+(0, 0):
        state, diagonal, _ = advance(state, y, H)
        k.append(diagonal)
    k[0] += balanced_shift
    c = (k[0]+128) % 256-128
    top = c+jitter_shift-balanced_shift
    k[0] -= c
    quot = [(a >> 8)+((b & 255) << 32) for a, b in zip(k, k[1:]+[0])]
    assert 256*value(quot) == value(k)
    delta = [[0, 0] for _ in range(20)]
    for i, x in enumerate(lower[3:]):
        delta[i][1] += x
    for i, x in enumerate(quot):
        delta[i][0] -= x
        for j, u in enumerate(taps):
            delta[i+j][1] -= 16*x*u
    for i, x in enumerate(taps):
        delta[i][0] += factor*top_square*x
    for i, x in enumerate(square_taps):
        delta[i][1] += 16*factor*top_square*x
    counts["taps"] += len(quot)*len(taps)+len(taps)+len(square_taps)
    return seed, delta, top


def rolling(planes, width, rows, strip, u, factor, theta):
    """Serialize the independent lanes after each strip has read its inverse columns."""
    assert width % strip == 0 and strip >= 23
    m = width*rows
    taps = limbs(u, 9)
    out = [None]*(2*m+1)
    counts = Counter()

    def packets(lane, start, stop):
        begin = 0 if lane == start == 0 else start-13
        for b in range(begin, stop):
            row = lane-(b < 0)
            packet = [0]*4
            for block, halo in enumerate((13, 5, 5, 13)):
                if b >= start-halo:
                    i = (block*rows+row)*width+b % width
                    packet[block] = lift(planes[i])
                    counts["lifts"] += 1
            yield packet

    for start in range(0, width, strip):
        for b in range(start, start+strip):
            for i in range(4*m+b, len(planes), width):
                if i != 4*m:
                    if planes[i] != ZERO:
                        raise ValueError("nonzero padding")
                    counts["padding"] += 1
        if start == 0:
            tail = list(packets(rows, 0, 0))
            top_square = lift(planes[4*m])
            counts["lifts"] += 1
            seed, delta, out[-1] = seam(tail, top_square, taps, limbs(u*u-1, 18),
                                        factor, theta, counts)
        for lane in range(rows):
            origin = lane*width+start
            lower = ZERO
            upper = seed if origin == 0 else ZERO
            stream = packets(lane, start, start+strip)
            pairs = folded(stream, taps, factor, counts, at_origin=origin == 0)
            for i, (f, g) in enumerate(pairs, max(0, origin-3)):
                if i < 20:
                    f += delta[i][0]
                    g += delta[i][1]
                lo_theta = theta[i] if i >= origin-1 else H
                hi_theta = theta[m+i] if i >= origin-1 else H
                lower, _, x = advance(lower, f, lo_theta)
                upper, _, y = advance(upper, g, hi_theta)
                if i >= origin:
                    assert out[i] is None and out[m+i] is None
                    out[i], out[m+i] = x, y
    assert counts["padding"] == len(planes)-4*m-1
    assert counts["lifts"] == 4*m+36*rows*(width//strip)+1
    assert counts["taps"] == 18*(m+3*rows*(width//strip)+10)+135
    return out, counts


def replay():
    rng = Random(166_133_764)
    total = Counter()
    extremes = (-(1 << 31), -1, 0, B, 2*B-1, 2*B, 2*B+(1 << 31)-1)
    for w in extremes:
        for v in extremes:
            assert unpack(pack(w, v)) == (w, v)
            total["packing edges"] += 1
    for width, rows in ((64, 2), (128, 3), (256, 2)):
        m = rows*width
        theta = table(rng, m)
        length = 16*B**m
        for u, factor in ((3, 1), (3+6*rng.randrange(2**357), 3), (U, 6)):
            modulus = length*length+u*length+1
            for square in (False, True) if width == 64 else (False,):
                if square:
                    row = [rng.randrange(1-B, B) for _ in range(2*m)]
                    row.append({1: -129, 3: 0, 6: 128}[factor])
                    raw = convolve(row, row)
                    assert value(raw) == value(row)**2
                else:
                    cap = Q//2
                    raw = [rng.randrange(-cap, cap+1) for _ in range(4*m)]+[129**2]
                    for edge in range(0, 4*m, width):
                        raw[edge], raw[edge+width-1] = -cap, cap
                assert 2*max(map(abs, raw)) < Q
                planes = [tuple(x*SCALE % p for p in (P0, P1, P2)) for x in raw]
                planes.extend([ZERO]*(2*width-1))
                y, _, top = corrected_rows(raw, m, u, factor)
                parts = [(0, 0, 0)]*2+[pieces(x) for x in y[:2*m]]
                diags = [parts[i][0]+parts[i-1][1]+parts[i-2][2] for i in range(2, len(parts))]
                _, expected, _ = recode(diags, top, theta)
                for strip in (32, 64, 128, 256):
                    if strip > width:
                        continue
                    out, counts = rolling(planes, width, rows, strip, u, factor, theta)
                    assert out == expected
                    assert (value(out)*length-factor*16**4*value(raw)) % modulus == 0
                    total.update(counts)
                    total["squares" if square else "stress"] += 1
                    total["digits"] += len(out)
                planes[4*m+1] = (0, 1, 0)
                try:
                    rolling(planes, width, rows, 32, u, factor, theta)
                except ValueError as exc:
                    assert str(exc) == "nonzero padding"
                    total["padding faults"] += 1
                else:
                    raise AssertionError("padding corruption missed")
    assert total["nibble carries"] > 0
    print("signed rolling replays", dict(total))


def cost():
    m = W*ROWS
    n = 2*m+1
    assert 40*m+4 == 166_133_764 and W*W-4*m-1 == 163_839
    # Reprice the ordinary 256-site boundary and tile passes at the same m.
    tiles = m//256
    control_lifts = 4*m+36*tiles+1
    control_bytes = (3*(20*W*W+8*n)+12*(control_lifts+163_839)
                     +8*n+2*23*32+8*tiles*34+4)
    control_products = 1_101_201_408+5*control_lifts
    control_tables = 12*209_829_888
    width_tables = 8*(64*(3+14)-63)+512+511*7
    assert width_tables == 12_289
    print("same-exponent control lifts, bytes, products, with table bytes",
          control_lifts, control_bytes, control_products, control_bytes+control_tables)
    for strip in (32, 64, 128, 256):
        groups = W//strip
        columns = W+13*groups
        lifts = 4*m+36*ROWS*groups+1
        taps = 18*(m+3*ROWS*groups+10)+135
        surface = 3*(12*W*W+8*n+4*W*columns)+8*n+8*ROWS*groups*(strip//8+2)+4
        products = 1_101_201_408+3*18_433*13*groups+5*lifts
        tables = control_tables+12*width_tables*13*groups
        print("strip, groups, columns, lifts, taps, bytes, products, with table bytes",
              strip, groups, columns, lifts, taps, surface, products, surface+tables)
        print("reductions, bytes, products, bytes with tables",
              f"{1-surface/control_bytes:.3%}", f"{1-products/control_products:.3%}",
              f"{1-(surface+tables)/(control_bytes+control_tables):.3%}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for the replay")
    replay()
    cost()
