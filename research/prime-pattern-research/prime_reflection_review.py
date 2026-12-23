"""Independent checks of three common-length reflection estimates."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import cos, exp, gcd, log2, pi, sin, sqrt

import numpy as np

from probe import EULER, HI, LO, exp_upper


def paired_estimates():
    minimum = 83_048_426-2**24+1
    assert (minimum-4068)//2560 >= 25_880
    assert (minimum-4068)//191 >= 346_800
    root = F(707107, 1000000)
    assert root**2 > F(1, 2)
    for chance, repeats in ((F(255, 256)**2/2, 1), (F(255, 1024), 3)):
        assert (1-chance*(1-root))**repeats < F(".855")
    assert F(".855")**40*2**9 < 1
    assert 3**200 < 2**317
    assert F("12.59690")*exp_upper(F(1024, 10*1129)) < F("13.81")
    assert 48*F("12.59690")/(166_096_853*LO*(1-F(1, 2**100))) < F(".00000526")
    for t, mixed, r, z, cap in ((1024, False, 0, 2300, ".0475"),
                                (1024, True, 0, 2000, ".0546"),
                                (1024, True, 1024, 1500, ".080"),
                                (3200, True, 0, 280, ".390"),
                                (5000, False, 0, 320, ".342"),
                                (16384, True, 0, 25900, ".00422")):
        bits = 78030 if t == 16384 else 5823
        rate = F(317, 200) if mixed else F(1)
        weight = 32 if z == 25900 else 24
        assert (1+2*z*HI)**2 < 2**weight
        margin = bits-27-(t+1).bit_length()-t*rate-r-2*z-weight
        assert margin > 103
        ratio = F("13.81") if r else F("12.59690")
        assert 6*(1+F(1, 2**100))*ratio/(z*LO) < F(cap)
    print("pair and triple bounds checked", minimum)


def profiles():
    half = 83_048_426
    assert (half-4196+7)//8 == 10_380_529
    assert F("12.59690")*(1+F(1, 2**102-1))**24 < F("12.597")
    for c, extra, cap in ((20, 1_000_000, 27), (17, 80_000, 23)):
        bound = EULER*c*HI*(1+1/(2*(c*LO)**2))*exp_upper(F(extra+2472, c*(2**c-1)))
        assert bound < cap
    assert cos(pi/8) < 2**(-1/9) and cos(pi*31/128) < 2**(-.45)
    assert exp(-pi*pi/576) < 2**(-1/41) and exp(-pi*pi*(31/64)**2/36) < 2**(-.09)
    assert 2**(-.84*10)/(1-2**(-.84)) < .0068
    tables = (
        (False, 0, 1_800_000, "12.597", ".000061"),
        (False, 1_000_000, 1_300_000, "27", ".000181"),
        (True, 0, 200_000, "12.597", ".00055"),
        (True, 80_000, 160_000, "23", ".00125"),
    )
    for ternary, extra, z, ratio, cap in tables:
        length = half-4196-extra
        samples = length-1 if ternary else 2*length
        rows = [(40_000, 334, 0), (125_000, 197, .06), (2*z, 102, .24)] if ternary else [
            (100_000, 74, 0), (500_000, 54, .023), (1_500_000, 32, .12), (2*z, 22, .25)]
        first = 11
        for last, windows, constant in rows:
            width = 2*(4062+extra+last)
            assert samples >= width*windows
            p = 2**(-windows/(41 if ternary else 9))
            if first == 11:
                q = 2**(-windows*(.09 if ternary else .45))
                assert p < 1/256 and width*q < .00027
                assert 2*(exp(width*q/(1-5*p))/(1-5*p)-1) < .041
            else:
                assert log2(1+p) < constant
                assert 1+2*constant*(4062+extra+first)-.84*(first-1) < -4000
            first = last+1
        assert 3*.041*.0068 < .00084
        assert F(1, 2**128)+6*F(ratio)*F("1.001")/(z*LO) < F(cap)
    print("profile window and probability estimates checked", len(tables))


def profile_controls():
    stats = Counter()
    length = 4
    for q in (3, 5, 9, 11, 15, 31):
        for h in range(1, q):
            if gcd(h, q) > 1:
                continue
            theta = h/q
            stats["zero after tripling"] += (3*h) % q == 0
            for ternary in (False, True):
                sums = defaultdict(complex)
                for word in range(1 << (2*length)):
                    bits = [(word >> i) & 1 for i in range(2*length)]
                    values = [bits[i]+bits[-1-i] for i in range(length)]
                    key = tuple(values if ternary else [v % 2 for v in values])
                    sums[key] += np.exp(2j*pi*((word*h) % q)/q)
                observed = sum(map(abs, sums.values()))/2**(2*length)
                expected = 1
                for i in range(length):
                    a, b = pi*2**i*theta, pi*2**(2*length-1-i)*theta
                    if ternary:
                        expected *= (1+abs(cos(a-b)))/2
                    else:
                        expected *= max(abs(cos(a)*cos(b)), abs(sin(a)*sin(b)))
                assert abs(observed-expected) < 1e-12
                stats["complete profiles"] += 1
    assert stats["zero after tripling"] == 2
    print("conditional factors", dict(stats))


def bit(value, i):
    return (value >> i) & 1


def local_matrix(wheel, shifts, carries, d, radius):
    """Eliminate one column bit and introduce one row bit per stage."""
    size = 1 << d
    states = np.arange(size)
    permutation = np.array([int(format(i, "0"+str(d)+"b")[::-1], 2) for i in range(size)])
    result = np.eye(size, dtype=complex)
    for i in range(d):
        j = d-1-i
        x = permutation & ((1 << (i+1))-1)
        y = states & ((1 << j)-1)
        xbit = bit(x, i)
        choices = []
        weight = 0
        for digit in (0, 1):
            yword = y+(digit << j)
            phase = 0
            for a, b in zip(shifts, carries):
                row = wheel*x+a
                col = wheel*yword+b
                ci = bit(row, i) ^ xbit
                bj = bit(col, j) ^ digit
                if digit == 0:
                    weight ^= ci ^ bj
                phase ^= (xbit & bit(col, j+1)) ^ (bit(row, i+1) & digit) ^ (ci & bit(col, j+1))
            prev = (states & ~(1 << j))+(digit << j)
            choices.append((1-2*phase)[:, None]*result[prev])
        result = (choices[0]+choices[1])*(radius**weight)[:, None]/2
    # Current state stores x bits in reverse order.
    return result[permutation]


def matrix_checks(wheel, stats):
    d = 4
    size = 1 << d
    side = 2*size
    shifts = [3+wheel*i for i in (0, 1, 7, 18)]
    x = np.arange(side)[:, None]
    y = np.arange(side)[None, :]
    carry_sets = sorted({tuple((wheel*i+a)//side for a in shifts) for i in range(side)})
    radius = sqrt(2)*np.exp(.373j)
    counts = []
    masks = [index for index in range(1, 16) if index.bit_count() % 2 == 0]
    for mask in masks:
        chosen = [j for j in range(4) if bit(mask, j)]
        offsets = [shifts[t] for t in chosen]
        rare = np.zeros((side, side), dtype=bool)
        for pattern in carry_sets:
            carries = [pattern[t] for t in chosen]
            trial = local_matrix(wheel, offsets, carries, d, radius)
            sign = np.ones((side, side), dtype=int)
            word = np.zeros_like(sign)
            boundary = np.zeros_like(sign)
            for offset, carry in zip(offsets, carries):
                left = wheel*x+offset
                right = wheel*y+carry
                for i in range(d+1):
                    sign *= 1-2*(bit(left, i) & bit(right, d-i))
                    if i < d:
                        word ^= (bit(left, i) ^ bit(right, d-1-i)) << i
                boundary ^= (bit(offset, 0) & bit(y, d)) ^ (bit(x, d) & bit(carry, 0))
                boundary ^= (bit(left, d) ^ bit(x, d)) & bit(carry, 0)
            weight = np.bitwise_count(word).astype(int)
            reduced = sign*(1-2*boundary)/size
            reconstructed = np.tile(trial, (2, 2))
            assert np.max(np.abs(reconstructed-reduced*radius**weight)) < 1e-12
            assert np.linalg.norm(trial, 2) <= 1+1e-12
            for h in range(d+1):
                fixed = (reduced*(weight == h))[:size, :size]
                assert np.linalg.norm(fixed, 2) <= 2**(-h/2)+1e-12
                stats["coefficient bounds"] += 1
            keep = np.ones(side, dtype=bool)
            for offset, carry in zip(shifts, pattern):
                keep &= (wheel*x[:, 0]+offset)//side == carry
            rare[keep] = weight[keep] < 2
            stats["weighted matrices"] += 1
        counts.append(rare.ravel().astype(np.int64))
    panel = np.array(counts)
    pairs = panel.T@panel
    assert pairs.sum() == sum(int(v.sum())**2 for v in panel)
    stats["ordered pairs"] += pairs.size
    # The sign matrix of the mixed two-bit pivot at a larger radius.
    assert np.linalg.norm(np.array([[1., 1.], [1., -1.]])*1.5/2, 2) > 1


def fixed_estimates():
    for z, extra, exceptions, exponent, limit in ((512, 8192, 0, 1100, ".214"),
                                                 (2_000_000, 8_004_096, 8191, 4_000_100, ".447")):
        loss = 2*z+48
        assert loss-exponent <= -28 and 2*loss < 166_096_853-1100
        assert loss+808+(2**24-83_048_426)//2 < -1100
        assert loss+808+2-extra//2 < -1100
        assert 6*F("12.59690")*(1+exceptions+F(1, 2**27))/(z*LO) < F(limit)
    stats = Counter()
    for wheel in (3, 15):
        matrix_checks(wheel, stats)
    print("even product controls", dict(stats))


def rectangle():
    ties = wrong = total = 0
    for a, b in product(range(32), repeat=2):
        for i in range(3):
            count = alternate = 1
            for j in (i, 5-i):
                low = (1 << j)-1
                one, other = b & low, (-1-a) & low
                ties += one == other
                count &= bit(a, j) ^ bit(b, j) ^ (one > other)
                alternate &= bit(a, j) ^ bit(b, j) ^ (one >= other)
            assert count == (bit(a+b, i) & bit(a+b, 5-i))
            wrong += count != alternate
            total += 1
    assert ties and wrong
    print("rectangle products, ties, non-strict failures", total, ties, wrong)


if __name__ == "__main__":
    paired_estimates()
    profiles()
    profile_controls()
    fixed_estimates()
    rectangle()

