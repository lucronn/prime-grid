"""Field-owned quartets and a packed scalar correction for the GFN carry."""

from random import Random

import numpy as np

from gfn_byte_carry import R, chunks_by_lane, montgomery, pack_columns
from gfn_dither import (
    AXES, COFACTORS, FIELDS, GUARD, HIGH, LOW, Plan, Q, SCALE, SPLIT, TABLE,
    carry, center, dot, nearest, shift, square,
)

HALF = 1 << 16
MASK24 = (1 << 24) - 1


def projections(pairs):
    return [hi*SPLIT + lo for hi, lo in pairs]


def tables(plan):
    # The integer part contributed by the high half is moved into byte rows.
    delta = [nearest(f, SCALE//HALF) for f in projections(plan.frac)[:-1]]
    expanded = []
    for a, d in zip(plan.whole[:-1], delta, strict=True):
        high = HALF*a + d
        expanded.extend((a, 256*a, high, 256*high))
    expanded.extend((1, 256, HALF, plan.whole[-1]))
    unsigned = [True, True, True, False]*11 + [True, True, False, False]
    return delta, pack_columns([expanded]*11, unsigned)


def bound():
    # High halves have an extra unit for a possibly negative floor.
    high_mass = sum((q//2+HALF-1)//HALF for q in FIELDS)
    # Conservatively allow 1 ulp beyond 1/2 in a projected coefficient.
    fraction = (11*(HALF-1)+6)*(SCALE//2+1)
    incoming = 45700*SCALE
    bound = (fraction + incoming + (high_mass*SCALE)//2)//SCALE + 2
    assert bound < 1 << 23
    print("Absolute residual bound", bound)
    return bound


def inputs(plan, weights, slopes, draws, delta, limit):
    frac = projections(plan.frac)
    original = []
    packed = []
    peak = 0
    for i, (row, u) in enumerate(zip(weights, draws, strict=True)):
        incoming = slopes[i-1] if i else -slopes[-1]
        small = (dot(row, frac) + incoming + u*(SCALE//TABLE))//SCALE
        adjustment = dot([x >> 16 for x in row[:-1]], delta)
        residual = small - adjustment
        assert abs(residual) <= limit and abs(row[-1]) <= 6
        peak = max(peak, abs(residual))
        last = (residual & MASK24) | ((row[-1] & 255) << 24)
        assert center(last, 1 << 24) == residual
        assert center(last >> 24, 256) == row[-1]
        packed.append(row[:-1] + [last])
        z = dot(row, plan.whole) + small
        assert z % 2 == (dot(row, plan.parity) + small) % 2
        original.append(z)
    return np.array(packed, dtype=np.int64), original, peak


def owner_words(staged, columns):
    # Each of 32 lanes emits four digits per field. Slot t owns fields
    # t, t+4, t+8 throughout reconstruction, with field eleven masked.
    chunks = chunks_by_lane(staged, *columns, last_mask=0x00008080)
    words = chunks[:, :, 0::2] + HALF*chunks[:, :, 1::2]
    assert not words[:, :, 2, 3].any()
    return words


def edges(plan, delta, columns, limit, rng):
    endpoints = (0, -1, 1, -(1 << 16), (1 << 16)-1, 127, -128)
    weights = [[x]*11+[0] for x in endpoints]
    weights += [[sign*(q//2) for q in FIELDS]+[6*sign] for sign in (-1, 1)]
    while len(weights) < 32:
        weights.append([rng.randint(-(q//2), q//2) for q in FIELDS]+[rng.randint(-6, 6)])
    slopes = [(-1)**i * 45699*SCALE for i in range(32)]
    staged, expected, peak = inputs(plan, weights, slopes, [0, TABLE-1]*16, delta, limit)
    wrong = staged.copy()
    wrong[:, -1] ^= 1 << 23
    for values, matrix, correct in (
        (staged, columns, True), (wrong, columns, False),
        (staged, tables_without_split(plan), False),
    ):
        words = owner_words(values, matrix)
        mismatches = 0
        for i, target in enumerate(expected):
            for j, q in enumerate(FIELDS):
                result = int(words[i%4, i//4, j//4, j%4])
                mismatches += (result - target) % q != 0
        assert (mismatches == 0) == correct
    return peak


def tables_without_split(plan):
    expanded = [a*256**k for a in plan.whole[:-1] for k in range(4)]
    expanded += [1, 256, HALF, plan.whole[-1]]
    return pack_columns([expanded]*11, [True, True, True, False]*11 + [True, True, False, False])


def replay(plan, delta, columns, limit, rng):
    n = 256
    digits = [rng.randrange(-plan.base//2, plan.base//2) for _ in range(n)]
    peak = 0
    failed = [False]*3
    for _ in range(3):
        draws = [rng.randrange(TABLE) for _ in digits]
        expected = carry(plan, digits, draws)
        coeffs = square(digits)
        assert max(map(abs, coeffs)) < GUARD*Q
        weights = [plan.weights(c, c & 1) for c in coeffs]
        slopes = [dot(row, projections(plan.slope)) for row in weights]
        staged, original, current = inputs(plan, weights, slopes, draws, delta, limit)
        peak = max(peak, current)
        owners = np.concatenate(
            [owner_words(staged[i:i+32], columns) for i in range(0, n, 32)], axis=1
        )
        for j, q in enumerate(FIELDS):
            raw = center(plan.scale*COFACTORS[j]*pow(R, -1, q), q)
            cancel = center(-plan.base, q)
            z = owners[:, :, j//4, j%4]
            last = [montgomery(int(word), q) for word in z[-1]]
            for group, previous in enumerate(shift(last)):
                for leg in range(4):
                    i = 4*group+leg
                    current = montgomery(int(z[leg, group]), q)
                    assert (current*R-original[i]) % q == 0
                    value = weights[i][j]*raw + current*cancel
                    actual = montgomery(value+previous, q)
                    assert (actual*R*R-expected[i]) % q == 0
                    failed[0] |= i == 0 and (value-previous-actual*R) % q != 0
                    failed[1] |= leg == 0 and (value-actual*R) % q != 0
                    other = int(owners[leg, group, j//4, (j+1)%4])
                    failed[2] |= (other-original[i]) % q != 0
                    previous = current
        assert all((a + b - c) % 2 == 0
                   for a, b, c in zip(coeffs, shift(original), expected, strict=True))
        digits = expected
    assert all(failed)
    return peak


def work():
    # Use the same scalar projections. A paired row can start with the
    # shared (small-common) offset, then subtract the row constant.
    paired = 11*(24+4) + 2
    common = 144 + 12 + 48 + 48 + 12
    dummy = 2*3 + 2*2 + 1
    split = common + 11*2 + 2 + dummy
    broadcast = common + 8*2 + 12*2 + dummy
    print("Region costs excluding common row initializers", paired, split, broadcast)
    for extra in (0, 22):
        for count in (split, broadcast):
            ratio = count*8323/((paired+extra)*8257)
            print("Paired row offset cost, proposal, saving %", extra, count, round(100*(1-ratio), 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    rng = Random(2026122157)
    limit = bound()
    for d in (LOW, *AXES, HIGH):
        for a in (1, 3):
            plan = Plan((d << 8)**4, a)
            delta, columns = tables(plan)
            edge_peak = edges(plan, delta, columns, limit, rng)
            power_peak = replay(plan, delta, columns, limit, rng)
            print("D, multiplier, max absolute residual on edges and trajectory",
                  d, a, edge_peak, power_peak)
    print("Edge congruences, outgoing field words", 8*32*11, 8*3*256*11)
    work()
