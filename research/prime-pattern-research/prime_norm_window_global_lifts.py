"""Threshold parity versus modular polynomial moments of the inverse curve."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt

from prime_norm_window_unary_lifts import horizontal, vertical


def moment_panel(t, origin, size, inverse):
    period = len(inverse)
    sums = [0]*8
    half = trimmed = count = wrong = 0
    for j in range(size):
        v = origin+j
        x = inverse[(t-vertical(v)) % period]
        y = inverse[(t+11-vertical(3*v-2)) % period]
        z = inverse[(37-vertical(v*v+1)) % period]
        values = (x, x*x, x**3, v*x, v*v*x*x, x*y, x*y*z, (t+v)*x*y*y)
        for k, value in enumerate(values):
            sums[k] += value
        if j < size//2:
            half += v*x
        if j < size-1:
            trimmed += x
        count += (x+7)//period-(x-10)//period
        wrong += (x+7)//period-(x-9)//period
    return [x % period for x in sums], half, trimmed, count, wrong


def miniature(stats):
    sample = {}
    for bits in (8, 10, 12):
        period = 1 << bits
        inverse = [None]*period
        for x in range(period):
            inverse[horizontal(x) % period] = x
        assert None not in inverse
        for depth in range(3, 7):
            size = 1 << depth
            delta = 1 << (bits-depth+1)
            for origin in (-size-3, 5):
                direct = Counter((horizontal(x)+vertical(v)) % period
                                 for v in range(origin, origin+size) for x in range(-7, 10))
                for index in range(64):
                    t = index*period//64+3
                    left = moment_panel(t, origin, size, inverse)
                    assert left[3] == direct[t]
                    stats["wrong threshold"] += left[3] != left[4]
                    for shift in (delta, -delta):
                        right = moment_panel(t+shift, origin, size, inverse)
                        assert right[3] == direct[(t+shift) % period]
                        assert left[0] == right[0]
                        assert (left[1]-right[1]) % period == period//2
                        assert (left[2]-right[2]) % period
                        stats["moment equalities"] += len(left[0])
                        stats["half defects"] += 1
                        pair = (left[3] % 2, right[3] % 2)
                        stats["parity flips"] += pair[0] != pair[1]
                        sample.setdefault(pair, (bits, depth, origin, t, shift))
    assert len(sample) == 4 and stats["wrong threshold"] and stats["parity flips"]
    total_errors = 0
    for pairs in product(sample, repeat=4):
        ones = sum(sum(pair[bit] for pair, bit in zip(pairs, bits)) % 2
                   for bits in product((0, 1), repeat=4))
        error = min(ones, 16-ones)
        assert error == 8*any(a != b for a, b in pairs)
        total_errors += error
        stats["conditional XORs"] += 1
    assert Fraction(total_errors, 16*4**4) == (1-Fraction(1, 2)**4)/2


def physical_checks():
    scale = 1 << 16
    cutoff = isqrt(3644*scale**2//9)
    energy = Fraction(9*cutoff**2, scale**2)
    assert Fraction("3643.96") < energy-Fraction(1, 1 << 40)
    assert energy+Fraction(1, 1 << 40) < 3644
    assert 3643+Fraction(8, 9)+Fraction(1, 16)+Fraction(1, 1 << 80) < Fraction("3643.96")
    max_block = 332_192_790-(110_730_963+172_942_849-1)+1
    assert max_block == 48_518_980
    x_low, x_high = 2*Fraction(".0175689"), 2*Fraction(".0175691")
    pair = Fraction("12.05153")+Fraction("7.382")/32768
    assert pair < Fraction("12.052")
    flip = x_low*(1-Fraction("0.000001")-Fraction(1, 2**23))-Fraction("12.052")*x_high**2
    error = (1-(1-flip)**24)/2
    assert error > Fraction(".19")
    print("clip multiple, worst block exponent", cutoff, max_block)
    print("single toggle and first bit error floors", float(flip), float(error))


if __name__ == "__main__":
    stats = Counter()
    miniature(stats)
    physical_checks()
    print(dict(stats))
