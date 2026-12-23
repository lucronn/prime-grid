"""Check the cubic shift unit, the periodic Newton numerator and the lower error."""
from collections import Counter

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply
from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, digit, eigenpair, mult, power, scaled_table, translate,
)
from quadratic_line_radius_strip_singular_grid_cmstride import differences

TILT = 1+2+8  # 1 + z + z^3


def ratio_checks():
    bits = 64
    mask = (1 << bits)-1
    table = scaled_table(151, bits)
    roots = [eigenpair(i, bits, table) for i in range(24, 44)]
    totals = Counter()
    for gap in (4, 8, 16):
        expected = power((TILT, 0), gap, bits)
        for i, root in enumerate(roots[:-gap]):
            inverse = power(root, 3*bits-1, bits)
            assert mult(root, inverse, mask) == (1, 0)
            ratio = mult(roots[i+gap], inverse, mask)
            error = add(ratio, expected)
            degree = 4*gap-2
            assert (error[0] | error[1]) & ((1 << degree)-1) == 0
            assert digit(error, degree) == 2+(i % 2)
            assert degree % gap
            totals[gap] += 1
    print("Fresh ratios", dict(totals))


def divide(numerator, denominator, width):
    assert denominator & 1
    mask = (1 << width)-1
    inverse = power((denominator, 0), width-1, width)[0]
    assert multiply(inverse, denominator, mask) == 1
    return multiply(numerator, inverse, mask)


def approximants(values, n, gap, width, tilt):
    """Direct periodic extension and the common denominator of Newton differences."""
    mask = (1 << width)-1
    factor = power((tilt, 0), n, width)[0]
    denominator = power((1 ^ (factor << (2*n)), 0), gap, width)[0]
    linear = 1 ^ (1 << (2*n))
    geometric = newton = 0
    for i, delta in enumerate(differences(values[:gap])):
        geometric ^= values[i] << ((2*i+1)*n)
        weight = power((linear, 0), gap-1-i, width)[0]
        newton ^= multiply(weight, delta, mask) << ((2*i+1)*n)
    assert (geometric ^ newton) & mask == 0
    return divide(geometric, denominator, width)


def comparisons():
    bits = 32
    table = scaled_table(65, bits)
    roots = [eigenpair(i, bits, table) for i in range(16)]
    stats = Counter()
    for h in range(2, 5):
        width = 2 << h
        walks = closed_walks(graph(h), 25)
        for n in (1, 3, 5, 7, 9, 13, 19, 25):
            values = [power(g, n, width)[1] for g in roots]
            for gap in (4, 8):
                approximate = approximants(values, n, gap, width, TILT)
                known = min(width, (2*gap+1)*n+3*gap+1)
                actual = translate(walks[n])
                error = approximate ^ actual
                assert error & ((1 << known)-1) == 0
                stats["additive digits"] += known
                if known == width:
                    assert translate(approximate) == walks[n]
                    stats["group slots"] += width
                    stats["long slots"] += width if n == 25 else 0
                if (2*gap+1)*n+3*gap < width:
                    old = approximants(values, n, gap, width, 3)
                    old_error = old ^ actual
                    assert old_error & -old_error == 1 << ((2*gap+1)*n+3*gap)
                    assert error & -error == 1 << ((2*gap+1)*n+4*gap-2)
                    stats["early failure of linear unit"] += 1
                    stats["unsafe high digits"] += error.bit_count()
    assert stats["early failure of linear unit"] and stats["unsafe high digits"]
    print("Approximants", dict(stats))


if __name__ == "__main__":
    ratio_checks()
    comparisons()
    n = 332192845
    assert 1 << 29 < 2*n < 2*n+3 < 1 << 30
    print("Smallest certified dyadic block at lag 22 is 2^", 166096398-29)
