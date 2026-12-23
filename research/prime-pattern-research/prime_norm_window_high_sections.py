"""Simultaneous diagonal extraction in the R coordinate over the binary field."""

from collections import Counter
from math import isqrt
from random import Random

from primitive import multiply
from prime_norm_window_boundary_pairs import unit_power
from prime_norm_window_dissections import (
    dilate, divide_series, evaluate, polynomial, section, theta, transport,
)


def inputs(width):
    mask = (1 << width)-1
    r = polynomial((d*n*n for d in (1, 2, 3, 6)
                    for n in range(1, isqrt(width)+1)), width)
    powers = [1]
    for _ in range(1, width):
        powers.append(multiply(powers[-1], r) & mask)
    z = unit_power(transport(theta(1, width), powers), 1, 9, width)
    u = section(unit_power(27, -1, 3, 3*width), 3)
    target = Counter()
    for x in range(-isqrt(width), isqrt(width)+1):
        for v in range(-isqrt(width), isqrt(width)+1):
            t = 2*x*x+x+9*v*v-2*v
            if t < width:
                target[t] += 1
    f = polynomial((t for t in target if target[t] % 2), width)
    return powers, z, multiply(z, u) & mask, f


def read_lanes(width, size, powers, z, zu, f, stats):
    low = (5*size-2)//9
    h = section(zu, size, low)
    n = width//size
    mask = (1 << n)-1
    r = powers[1]
    p = divide_series(unit_power(z, 72, 1, n), 15, n)
    plain = multiply(h, unit_power(p, 5, 9, n)) & mask
    recovered = evaluate(plain ^ ((plain << 1) & mask), powers) & mask
    expected = section(f, size, low)
    assert recovered == expected
    stats["all high"] += n
    stats["no Jacobian"] += ((evaluate(plain, powers) & mask) ^ expected).bit_count()

    lane_width = n//8
    lane_mask = (1 << lane_width)-1
    lanes = {}
    g = section(h ^ (h << 1), 2)
    zeta = [section(g, 4, j) & lane_mask for j in range(4)]
    for bit in (1, 2):
        for j in range(4):
            if j & bit:
                zeta[j] ^= zeta[j ^ bit]
    for d in (0, 2, 4, 6):
        m = unit_power(3, d+1, 1, 8)
        y = section(multiply(h, m), 8, d) & lane_mask
        assert y == zeta[d//2]
        # The exponent is 2/3−d/2, with d even.
        factor = multiply(unit_power(z, 9*d+5, 1, lane_width),
                          unit_power(3, 2-3*(d//2), 3, lane_width)) & lane_mask

        def apply(operand):
            return evaluate(multiply(operand, factor) & lane_mask, powers) & lane_mask

        b = apply(y)
        lanes[d] = b
        assert b == section(expected, 8, d)
        stats["split"] += lane_width
        stats["wrong lane"] += (b ^ section(expected, 8, d+1)).bit_count()
        stats["no polynomial"] += (b ^ apply(section(h, 8, d))).bit_count()
        wrong_y = y ^ (section(h, 8, 7) << 1)
        stats["lost carry"] += (b ^ apply(wrong_y)).bit_count()

        # Independent q normalization. Remove the Euler unit in q and
        # compare the R-side weighted mix, including all wrapped indices.
        level = 8*size
        residue = low+size*d
        normalized = divide_series(dilate(b, level, width) << residue, f, width)
        rhs = multiply(normalized, unit_power(1 ^ r, 1+size*(d-7), 1, width))
        rhs &= (1 << width)-1
        mixture = 0
        for a in range(d+2):
            if a & (d+1) == a:
                old = low+size*((d-a) % 8)
                old_section = section(zu, level, old)
                mixture ^= dilate(old_section, level, width) << (old+size*a)
                stats["mixed taps"] += 1
        actual = divide_series(mixture, zu, width)
        assert evaluate(actual, powers) & ((1 << width)-1) == rhs
        stats["normalized"] += width

        # Sum the eight conjugate native residues before dividing by F.
        summed = 0
        for k in range(8):
            old = low+size*k
            summed ^= dilate(section(f, level, old), level, width) << old
        assert summed == dilate(expected, size, width) << low
        trace = divide_series(summed, f, width)
        base = divide_series(dilate(h, size, width) << low, zu, width)
        left = multiply(trace, unit_power(1 ^ r, 1+size*(d-7), 1, width))
        right = multiply(evaluate(base, powers) & ((1 << width)-1),
                         unit_power(1 ^ r, size*(d-6), 1, width))
        assert (left ^ right) & ((1 << width)-1) == 0
        stats["relative trace"] += width
    return lanes, expected


def merged_checks(lanes, expected, stats):
    rng = Random(4509)
    for start in (0, 12, 30, 56):
        panel = [(start+6*j+128*d, 1+2*(4*j+d)) for j in range(16) for d in range(4)]
        for trial in range(9):
            requests = panel if not trial else rng.choices(panel, k=41)
            if trial == 8:
                requests += requests
            for bit in range(7):
                rows = Counter(i for i, tag in requests if tag >> bit & 1)
                keep = [i for i, count in rows.items() if count % 2]
                target = max((i//8 for i in keep), default=0)
                terms, answer = set(), 0
                for i in keep:
                    j, d = divmod(i, 8)
                    shift = target-j
                    answer ^= lanes[d] << shift
                    terms.add(9*d+5-72*shift)
                assert len(terms) == len(keep)
                assert (answer >> target & 1) == sum(expected >> i & 1 for i in keep) % 2
                stats["mask bits"] += 1
                stats["empty"] += not keep
                stats["distinct"] += len(keep)


def price():
    for l in (2, 4, 8, 16):
        powers = set()
        taps = 0
        for d in range(0, l, 2):
            powers.add((72*d+40) % l)
            m = (-3*d-5*pow(3, -1, l)) % l
            taps += 1 << m.bit_count()
        assert taps == 2*3**(l.bit_length()-2)
        print("split, residual Z powers, taps", l, sorted(powers), taps)


if __name__ == "__main__":
    stats = Counter()
    width = 4096
    data = inputs(width)
    for size in (4, 256):
        lanes, expected = read_lanes(width, size, *data, stats)
        if size == 4:
            merged_checks(lanes, expected, stats)
    price()
    print(dict(stats))
    assert all(stats[k] for k in ("no Jacobian", "wrong lane", "no polynomial",
                                  "lost carry", "empty"))
