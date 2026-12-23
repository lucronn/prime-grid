"""Construct the common ninth root by a ternary orbit over F_2."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt
from random import Random

from primitive import multiply
from prime_norm_window_boundary_pairs import unit_power
from prime_norm_window_dissections import dilate, divide_series, polynomial, section, theta, transport


def order(poly):
    assert poly
    return (poly & -poly).bit_length()-1


def cube(poly, width):
    return multiply(poly, dilate(poly, 2, width)) & ((1 << width)-1)


def reverted_series(width):
    """Directly solve R(q) substitution using its triangular coefficient matrix."""
    squares = polynomial((d*j*j for d in (1, 3) for j in range(1, isqrt(width)+1)), width)
    r = squares ^ dilate(squares, 2, width)
    powers = [1]
    for _ in range(1, width):
        powers.append(multiply(powers[-1], r) & ((1 << width)-1))
    return r, powers, transport(theta(1, width), powers)


def orbit_checks(width, stats):
    mask = (1 << width)-1
    r, powers, v = reverted_series(width)
    expected = unit_power(v, 1, 9, width)
    orbit = 2
    product = wrong = 1
    steps = []
    approximants = []
    while orbit:
        degree = 3**len(steps)
        assert order(product ^ expected) == order(orbit) == degree
        assert orbit == transport(dilate(r, degree, width), powers)
        stats["first errors"] += 1
        stats["orbit bits"] += width
        steps.append(orbit)
        denominator = 27*degree
        factor = unit_power(1 ^ orbit, 1, denominator, width)
        approximants.append(product)
        product = multiply(product, factor) & mask
        wrong_factor = unit_power(1 ^ (1 << degree), 1, denominator, width)
        wrong = multiply(wrong, wrong_factor) & mask
        orbit = cube(1 ^ unit_power(1 ^ orbit, 1, 3, width), width)
    assert expected == product
    stats["ordinary cubing"] = (wrong ^ expected).bit_count()
    stats["lost last factor"] = (approximants[-1] ^ expected).bit_count()
    backwards = 1
    for step in reversed(steps):
        backwards = unit_power(multiply(1 ^ step, backwards) & mask, 1, 3, width)
    assert backwards == v == cube(cube(product, width), width)
    return product, approximants


def signed_checks(z, width, stats):
    mask = (1 << width)-1
    p = divide_series(unit_power(z, 72, 1, width), 15, width)
    u = section(unit_power(27, -1, 3, 3*width), 3)
    wrong = multiply(z, u) & mask
    current = multiply(wrong, unit_power(p, 2, 9, width)) & mask
    counts = Counter()
    bound = isqrt(width)
    for x in range(-bound, bound+1):
        for v in range(-bound, bound+1):
            t = 2*x*x+x+9*v*v-2*v
            if t < width:
                counts[t] += 1
    bits = []
    coefficients = []
    for t in range(width):
        coefficients.append(current)
        bit = current >> t & 1
        assert bit == counts[t] % 2
        bits.append(bit)
        stats["signed bits"] += 1
        stats["lost fractional shift"] += bit != (wrong >> t & 1)
        current = multiply(current, p) & mask
        wrong = multiply(wrong, p) & mask

    rng = Random(3217)
    supports = []
    for base in (2, 6, 10, 14, 18, 22):
        for trial in range(6):
            indices = list(range(16))
            if trial:
                indices = rng.choices(indices, k=23)
            expected = recovered = 0
            tags = Counter()
            for index in indices:
                d, i = divmod(index, 4)
                t = base+12*i+64*d
                tag = 1+2*index
                tags[t] ^= tag
                expected ^= tag*(counts[t] % 2)
                recovered ^= tag*bits[t]
            assert expected == recovered
            stats["tagged bits"] += 5
            for bit in range(5):
                support = tuple(t for t, tag in tags.items() if tag >> bit & 1)
                if support:
                    supports.append(support)
    return supports, coefficients, u


def shifted_sum(coefficients, support, width):
    top = max(support)
    total = 0
    for t in support:
        total ^= coefficients[t] << (top-t)
    return total & ((1 << width)-1)


def joint_checks(approximants, supports, exact, u, width, stats):
    mask = (1 << width)-1
    upper = max(max(support) for support in supports)
    for depth, z in enumerate(approximants):
        p = divide_series(unit_power(z, 72, 1, width), 15, width)
        base = multiply(z, u) & mask
        entries = [multiply(base, unit_power(p, 2, 9, width)) & mask]
        for _ in range(upper):
            entries.append(multiply(entries[-1], p) & mask)
        vz = Fraction(9**depth-1, 24*9**depth)
        vp = 72*vz-3
        assert vp == Fraction(-3, 9**depth)
        values = [vz-Fraction(2, 3)+(t+Fraction(2, 9))*vp for t in range(upper+1)]
        for support in supports:
            delta = shifted_sum(entries, support, width) ^ shifted_sum(exact, support, width)
            assert order(delta) == 3**depth
            stats["joint first errors"] += 1
            if depth:
                top = max(support)
                minimum = min(values[t] for t in support)
                assert [t for t in support if values[t] == minimum] == [top]
                assert minimum == (72*top+17)*vz-3*top-Fraction(4, 3)
                assert minimum.denominator == 3**(2*depth+1)
                stats["joint denominators"] += 1
    print("nonempty tag supports", len(supports))


def local_root(poly, denominator, precision):
    """Keep a fixed number of terms after the leading monomial at R=1."""
    v, remainder = divmod(order(poly), denominator)
    assert remainder == 0
    unit = poly >> (v*denominator)
    root = unit_power(unit, 1, denominator, precision)
    check = root
    while denominator > 1:
        check = cube(check, precision)
        denominator //= 3
    assert check == unit & ((1 << precision)-1)
    return root << v


def local_checks(stats):
    precision = 512
    for depth in range(1, 4):
        scale = 3**(2*depth+1)
        delta = 1 << scale
        product = 1
        for j in range(depth):
            assert order(delta) == scale//3**j
            part = local_root(delta, 3**(j+3), precision)
            product = multiply(product, part)
            stats["local radicals"] += 1
            h = local_root(delta, 3, precision)
            cap = order(h)+precision
            delta = h ^ dilate(h, 2, cap) ^ cube(h, cap)
        v = order(product)
        assert v == (9**depth-1)//8
        if depth > 1:
            assert order((product >> v) ^ 1) == 3**(depth+2)
        print("depth, local order, scale", depth, v, scale)
    valuation = Fraction(0)
    for depth in range(1, 65):
        valuation += Fraction(1, 3**(2*depth+1))
        assert valuation == Fraction(9**depth-1, 24*9**depth)
        assert valuation.denominator == 3**(2*depth+1)
        stats["denominators"] += 1


def kernel_checks(stats):
    for depth in range(3, 13):
        half = 1 << (depth-1)
        a = half-1 if (half-1) % 3 else half+1
        first = (a*a-1) >> depth
        for n in range(1, first+1):
            value = (n << depth)+1
            root = isqrt(value)
            assert (root*root == value and root % 3 != 0) == (n == first)
        stats["kernel sections"] += 1


def physical_costs():
    assert 3**41 < 2**67 < 3**43
    with localcontext() as context:
        context.prec = 40
        log2 = Decimal(2).ln()
        log3 = Decimal(3).ln()
        bound = (332_192_808-18)*log2+Decimal(3636).ln()
        depth = int(bound/log3)+1
        print("minimum orbit depth, log2 basis size", depth, (2*depth+1)*log3/log2)


if __name__ == "__main__":
    stats = Counter()
    width = 1024
    z, approximants = orbit_checks(width, stats)
    supports, exact, u = signed_checks(z, width, stats)
    joint_checks(approximants, supports, exact, u, width, stats)
    local_checks(stats)
    kernel_checks(stats)
    physical_costs()
    print(dict(stats))
    assert all(stats[k] for k in ("ordinary cubing", "lost last factor", "lost fractional shift"))
