"""Finite reflected-product, carry, frequency and probability checks."""

from collections import Counter
from fractions import Fraction as F
from math import prod, sqrt

import numpy as np

from probe import LO, exp_upper


def physical():
    length, tests = 83_048_426, 1 << 24
    rank_bits = length-tests+1
    assert (F(241422, 100000))**125 < 2**159
    assert (F(141422, 100000))**2 > 2
    assert 30*exp_upper(F(8_000_000, 24*2**24)) < 31
    for modular, mixed, z in ((0, False, 8_100_000), (0, True, 5_800_000),
                              (8_000_000, False, 4_100_000), (8_000_000, True, 1_800_000)):
        cost = F(159, 125) if mixed else F(1)
        headroom = F(rank_bits, 2)-808-cost*tests-modular
        assert 1+2*z < 2**24
        assert headroom > 2*z+48+120
        assert 2*length+1-modular-2*z > 2*z+48+120
        ratio = F(31) if modular else F("12.59690")
        cap = (1+F(1, 2**110))*6*ratio/(z*LO)
        assert cap < F(".00016")
        print("remainder bits, mixed, z, slack before Fourier sum, six cap",
              modular, mixed, z, float(headroom), float(cap))


def reverse(word, bits):
    return int(format(word, "0"+str(bits)+"b")[::-1], 2)


def signs(left, right, bits):
    """Return signs for dot parity and bit one of the reflected distance."""
    mask = (1 << bits)-1
    reverse_map = np.array([reverse(v, bits) for v in range(mask+1)])
    a = left[:, None] & mask
    b = reverse_map[right & mask]
    dot = 1-2*(np.bitwise_count(a & b).astype(np.int16) & 1)
    second = 1-2*((np.bitwise_count(a ^ b).astype(np.int16) >> 1) & 1)
    first_count = np.bitwise_count(a).astype(np.int16)
    last_count = np.bitwise_count(b).astype(np.int16)
    multiplier = (first_count >> 1)+(last_count >> 1)+(first_count & last_count & 1)
    assert np.array_equal(second, dot*(1-2*(multiplier & 1)))
    return dot, second


def literal(left, right, bits):
    counts = Counter()
    for j in range(bits):
        u, v = (left >> j) & 1, (right >> (bits-1-j)) & 1
        counts["product"] += u*v
        counts["distance"] += u ^ v
    return (-1)**counts["product"], (-1)**(counts["distance"] >> 1)


def product_sign(values, mask):
    return prod(value for i, value in enumerate(values) if mask >> i & 1)


def panel(length, wheel, stats):
    side = 1 << length
    x = np.arange(side)
    y = np.arange(2*side)
    lengths = [length, length-1, length-2]
    shifts = [3+wheel*t for t in (0, 7, 43)]
    low = [(wheel*x+shift) % side for shift in shifts]
    carries = [(wheel*x+shift)//side for shift in shifts]
    cells = sorted(set(zip(*carries)))
    assert len(cells) <= 1+len(shifts)*wheel
    stats["carry patterns"] += len(cells)
    for cell in cells:
        fixed = [signs(word, wheel*y+carry, bits)[0]
                 for word, carry, bits in zip(low, cell, lengths)]
        for mask in range(1, 8):
            size = 1 << max(b for i, b in enumerate(lengths) if mask >> i & 1)
            matrix = product_sign(fixed, mask)[:size, :size]
            assert np.array_equal(matrix@matrix.T, size*np.eye(size, dtype=int))
            stats["orthogonal blocks"] += 1

    raw, mixed = [], []
    for i, (shift, bits) in enumerate(zip(shifts, lengths)):
        right = wheel*y[None, :]+carries[i][:, None]
        dot, distance = signs(low[i], right, bits)
        for a in range(side):
            for b in range(2*side):
                word = wheel*(a+side*b)+shift
                check = literal(word % side, word//side, bits)
                assert check == (dot[a, b], distance[a, b])
                stats["literal pairs"] += 1
        raw.append(dot)
        mixed.append(distance if i != 1 else dot)

    for mask in range(1, 8):
        size = 1 << max(b for i, b in enumerate(lengths) if mask >> i & 1)
        matrix = product_sign(raw, mask)[:size]
        stats["unfrozen failures"] += not np.array_equal(matrix@matrix.T, 2*side*np.eye(size))

    anchor = x[:, None]+side*y[None, :]
    for values in (raw, mixed):
        output = sum((v < 0).astype(int) << i for i, v in enumerate(values))
        for modulus, residue in ((1, 0), (3, 2), (4, 1)):
            keep = anchor % modulus == residue
            for denominator in (1, 5, 11):
                phase = np.exp(2j*np.pi*(anchor % denominator)/denominator)*keep
                transforms = [phase.mean()]
                for mask in range(1, 8):
                    value = (phase*product_sign(values, mask)).mean()
                    bits = max(b for i, b in enumerate(lengths) if mask >> i & 1)
                    extra = (mask & 5).bit_count() if values is mixed else 0
                    assert abs(value) <= sqrt(len(cells)*2**(extra-bits))+1e-12
                    transforms.append(value)
                    stats["joint transforms"] += 1
                for key in range(8):
                    direct = phase[output == key].sum()/anchor.size
                    expanded = sum((-1)**((key & j).bit_count())*v
                                   for j, v in enumerate(transforms))/8
                    assert abs(direct-expanded) < 1e-12
                    stats["transcript sums"] += 1

    first = signs(wheel*x, wheel*y, length)[0]
    last = signs(wheel*x, wheel*y+wheel*(side//2), length)[0]
    assert np.array_equal(first*last, np.broadcast_to((1-2*(x & 1))[:, None], first.shape))
    stats["repeated lengths fail"] += 1


if __name__ == "__main__":
    physical()
    stats = Counter()
    for length, wheel in ((5, 3), (6, 15)):
        panel(length, wheel, stats)
    assert stats["unfrozen failures"] and stats["repeated lengths fail"] == 2
    print("reflected controls", dict(stats))

