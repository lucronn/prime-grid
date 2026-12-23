"""Ternary section identities and binary carry masks in the R coordinate."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt
from random import Random

from primitive import multiply
from prime_norm_window_dissections import dilate, divide_series, polynomial, section, theta, transport


def unit_power(poly, numerator, denominator, width):
    """Odd-denominator power by the finite Frobenius product."""
    assert poly & 1 and denominator % 2
    modulus = 1 << (width-1).bit_length()
    exponent = numerator*pow(denominator, -1, modulus) % modulus
    mask = (1 << width)-1
    value = 1
    while exponent:
        step = exponent & -exponent
        value = multiply(value, dilate(poly, step, width)) & mask
        exponent -= step
    return value


def first_steps(width, stats):
    size = 9*width
    mask = (1 << size)-1
    a = theta(1, size)
    e = polynomial((d*j*j for d in (1, 3) for j in range(1, isqrt(size)+1)), size)
    k = e ^ dilate(e, 3, size)
    assert k == polynomial((j*j for j in range(1, isqrt(size)+1) if j % 3), size)
    k2 = dilate(k, 2, size)
    k3 = multiply(k, k2) & mask
    r = e ^ dilate(e, 2, size)
    assert r == k ^ k2 ^ k3
    assert k3 == dilate(r, 3, size)
    assert unit_power(a, 3, 1, size) == (multiply(dilate(a, 3, size),
                                                 unit_power(1 ^ k, 3, 1, size)) & mask)
    g = 1 ^ dilate(e, 2, size)
    assert g == dilate(g, 3, size) ^ k2
    d = multiply(a, g) & mask
    cap = 3*width
    keep = (1 << cap)-1
    for digit, rem in enumerate((g ^ r, g, 1)):
        power = unit_power(a, 1+8*digit, 3, cap)
        denom = unit_power(1 ^ r, -digit, 1, cap)
        predicted = multiply(multiply(power, denom) & keep, rem & keep) & keep
        assert predicted == section(d, 3, digit)
        stats["first digits"] += cap
    cone = unit_power(3, -1, 3, 3*width)
    c = section(cone, 3)
    assert c == polynomial((j for j in range(width) if (3*j) & 0xAAAA == 0), width)
    powers = [1]
    keep = (1 << width)-1
    for _ in range(1, width):
        powers.append(multiply(powers[-1], r & keep) & keep)
    c_at_r = 0
    for i in range(width):
        if c >> i & 1:
            c_at_r ^= powers[i]
    predicted = multiply(unit_power(a, 17, 9, width), c_at_r) & keep
    assert predicted == section(d, 9, 2)
    stats["wrong second digit"] += (predicted ^ section(d, 9, 5)).bit_count()
    return a & keep, c, powers, predicted


def paired_reader(width, a, c, powers, expected, stats):
    mask = (1 << width)-1
    v = transport(a, powers)
    z = unit_power(v, 1, 9, width)
    series = divide_series(dilate(v, 8, width), 15, width)
    assert transport(powers[1] >> 1, powers) & (mask >> 1) == series & (mask >> 1)
    u = multiply(c, unit_power(3, -1, 3, width)) & mask
    assert u == section(unit_power(27, -1, 3, 3*width), 3)
    plain = multiply(z, u) & mask
    shifted = multiply(plain, unit_power(series, 2, 9, width)) & mask
    counts = Counter()
    for x in range(-isqrt(width), isqrt(width)+1):
        for y in range(-isqrt(width), isqrt(width)+1):
            t = 2*x*x+x+9*y*y-2*y
            if t < width:
                counts[t] += 1
    bits = []
    for t in range(width):
        bit = shifted >> t & 1
        assert bit == (expected >> t & 1) == counts[t] % 2
        bits.append(bit)
        stats["lost Jacobian"] += (shifted << 1) >> t & 1
        stats["lost high operator"] += (plain >> t & 1) != bit
        stats["signed levels"] += 1
        stats["multiple"] += counts[t] > 1
        shifted = multiply(shifted, series) & mask
    rng = Random(275)
    for base in (2, 6, 10, 14, 18, 22):
        for sample in range(6):
            direct = recovered = 0
            slots = [(i, d) for i in range(4) for d in range(4)]
            if sample:
                slots = rng.choices(slots, k=23)
            for i, d in slots:
                t = base+12*i+64*d
                tag = 1+2*(i+4*d)
                direct ^= tag*(counts[t] % 2)
                recovered ^= tag*bits[t]
            assert direct == recovered
            stats["weighted bits"] += 5


def transition(state, digit):
    x, y = state
    return ((x, x ^ y), (x ^ y, y), (y, 0), (x, 0))[digit]


def low_row(word, depth):
    state = (1, 0)
    for _ in range(depth):
        word, digit = divmod(word, 4)
        state = transition(state, digit)
    return state


def carry_checks(stats):
    for state in ((1, 0), (0, 1), (1, 1)):
        for total in range(3):
            hits = 0
            for d in range(4):
                x, y = transition(state, d)
                hits += (x, x ^ y, y)[(-total-d) % 3]
            assert hits >= 2
            stats["last digits"] += 1

    # Independent linear recurrence for the two high taps.
    taps = bytearray(4**6*24)
    taps[0] = 1
    for j in range(1, len(taps)):
        n, d = divmod(j, 4)
        if d == 0:
            taps[j] = taps[n] ^ taps[n-1]
        elif d != 2:
            taps[j] = taps[n]

    old, union = 1, 3
    for depth in range(1, 7):
        size = 4**depth
        residue = -2*pow(9, -1, size) % size
        live = 0
        offsets = set()
        for r in range(size):
            carry, word = divmod(3*(residue-r), size)
            first, second = low_row(word, depth)
            live += bool(first or second)
            if first:
                offsets.add(carry)
            if second:
                offsets.add(carry-1)
            for j in (0, 1, 2, 3, 5):
                address = 3*(size*j+residue-r)
                index = 3*j+carry
                direct = taps[address] if address >= 0 else 0
                got = first*taps[index] if index >= 0 else 0
                if index > 0:
                    got ^= second*taps[index-1]
                assert direct == got
                wrong = first*taps[3*j] ^ (second*taps[3*j-1] if j else 0)
                stats["lost carry"] += wrong != got
                stats["split bits"] += 1
        assert len(offsets) <= 5 and live == union
        last = sum(taps[3*j] for j in range(size))
        assert 2*old <= last <= live
        print("depth, union, last, offsets", depth, live, last, sorted(offsets))
        old, union = union, 2*union+4*old


def valuation_checks(stats):
    for depth in range(2, 10):
        for prefix in range(2, 3**depth, 9):
            offset = Fraction(17, 3)
            valuation = Fraction(2)
            digits = prefix//3
            for _ in range(1, depth):
                digits, d = divmod(digits, 3)
                valuation += (4*d-offset)/3
                offset = (offset+8*d)/3
            assert offset == Fraction(8*prefix+1, 3**depth)
            assert valuation.denominator == 3**depth
            assert (3*(valuation-(offset-1)/2)).denominator == 1
            stats["pole denominators"] += 1
    assert 3**42 < 2**67 < 3**43
    with localcontext() as context:
        context.prec = 40
        log_rate = (1+Decimal(5).sqrt()).ln()/Decimal(2).ln()
        upper = 55_365_481*log_rate
        lower = upper+Decimal(6).ln()/Decimal(2).ln()-2*log_rate
        assert 93_802_517 < lower < upper < 93_802_519
        print("physical support exponent", lower, upper)


if __name__ == "__main__":
    stats = Counter()
    width = 729
    paired_reader(width, *first_steps(width, stats), stats)
    carry_checks(stats)
    valuation_checks(stats)
    print(dict(stats))
    assert all(stats[k] for k in ("lost Jacobian", "lost high operator", "lost carry",
                                   "wrong second digit", "multiple"))
