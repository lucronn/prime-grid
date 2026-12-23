"""First fourteen digits of the quotient at three dyadic spacings."""

from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, digit, eigenpair, mult, power, scaled_table,
)


def roots_through(count, bits):
    table = scaled_table(2*(count-1)+bits+1, bits)
    return [eigenpair(i, bits, table) for i in range(count)]


def quotient(root, shifted, gap, width):
    order = 4*gap-2
    bits = order+width
    period = 1 << (bits-1).bit_length()
    mask = (1 << bits)-1
    inverse = power(root, 3*period-1, bits)
    unit = power((11, 0), period-gap, bits)
    ratio = mult(unit, mult(shifted, inverse, mask), mask)
    a, b = add(ratio, (1, 0))
    assert (a | b) & ((1 << order)-1) == 0
    return a >> order, b >> order


def word(pair, width):
    return "".join(str(digit(pair, j)) for j in range(width))


def periods(pairs, width):
    result = []
    for j in range(width):
        values = [digit(pair, j) for pair in pairs]
        period = len(values)
        while period > 1 and values[:period//2] == values[period//2:period]:
            period //= 2
        result.append(period)
    return result


def census(roots, width):
    samples = {}
    for gap in (4, 8, 16):
        pairs = [quotient(roots[i], roots[i+gap], gap, width) for i in range(gap)]
        samples[gap] = pairs
        print("Gap and periods", gap, periods(pairs, width))
        print("First four rows", [word(p, width) for p in pairs[:4]])
        for i, pair in enumerate(pairs):
            assert digit(pair, 0) == 2+i % 2
            assert digit(pair, 1) == (gap.bit_length()-1) % 2
        if gap > 4:
            previous = samples[gap//2]*2
            delta = [add(a, b) for a, b in zip(previous, pairs)]
            print("Change periods", periods(delta, width))
            print("Change after removing phase digit", word(add(delta[0], (2, 0)), width))
    assert digit(add(samples[8][0], samples[8][2]), 2) == 1
    return samples


if __name__ == "__main__":
    width = 14
    roots = roots_through(32, 62+width)
    census(roots, width)
    base = scaled_table(2*32+126+width+1, 126+width)
    pair = quotient(eigenpair(0, 126+width, base), eigenpair(32, 126+width, base), 32, width)
    print("Gap 32 start zero", word(pair, width))
