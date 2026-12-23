"""Mixed numerator sections, relative orders and ranks for the true cone."""
from collections import Counter
from functools import cache

from quadratic_line_radius_strip_singular_grid_cmbilateral import (
    BITS, completed, inverse, normalized, root,
)
from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply, positions, square
from quadratic_line_radius_strip_singular_grid_cmslope import (
    eigenpair, mult, power, scaled_table, translate,
)


def section(poly, residue, width):
    group = translate(poly)
    packed = sum(1 << (i//width) for i in positions(group) if i % width == residue)
    return translate(packed)


def convolve(left, right, bits):
    mask = (1 << bits)-1
    result = Counter()
    for i, a in left.items():
        for j, b in right.items():
            result[i+j] ^= multiply(a, b, mask)
    return {i: a for i, a in result.items() if a}


def odd(row):
    return {i: a for i, a in row.items() if i % 2}


def frobenius(row, bits):
    return {2*i: square(a, (1 << bits)-1) for i, a in row.items()
            if (a & -a)**2 < 1 << bits}


def numerator(row, width, bits):
    result = odd(row)
    while width > 1:
        result = convolve(result, row, bits)
        row = frobenius(row, bits)
        width //= 2
    return result


@cache
def reciprocal(bits):
    # K^bits is one at this precision.
    row = completed(0)
    result = {0: 1}
    size = bits
    while size > 1:
        result = convolve(result, row, bits)
        row = frobenius(row, bits)
        size //= 2
    assert convolve(result, completed(0), bits) == {0: 1}
    return result


def projections():
    initial = completed(0)
    expected = closed_walks(graph(4), 15)
    counts = Counter()
    for n in range(1, 16, 2):
        rows = [odd(initial)]
        for width in (2, 4, 8, 16, 32):
            bits = BITS//width
            new = [{} for _ in range(width)]
            observed = 0
            for address, row in enumerate(rows):
                product = convolve(row, initial, 2*bits)
                for r in (0, 1):
                    slot = address+r*len(rows)
                    child = new[slot]
                    for i, x in product.items():
                        if (i-(n//len(rows))) % 2 == 0:
                            value = section(x, r, 2)
                            if value:
                                child[i//2] = value
                    answer = convolve(child, reciprocal(bits), bits).get(n//width, 0)
                    observed |= sum(1 << (slot+width*i) for i in positions(translate(answer)))
                    counts["low zero"] += bits if slot == 0 else 0
            assert observed == expected[n]
            counts["first" if n < 9 else "fresh"] += BITS
            rows = new
    print("Walk slots across five depths", dict(counts))


@cache
def grid():
    result = [1]
    for i in range(16):
        base = result[-1]
        for j in (1, 2):
            result.append(multiply(base, normalized(i, j), 65535))
    assert result[-1] == 1
    return result[:-1]


@cache
def mixed(v, r):
    result = 0
    for ell in (-2, -1, 0, 1):
        offset = 2*ell*ell+ell
        left = grid()[(v-2*ell) % 32]
        right = grid()[(v+1+2*ell) % 32]
        term = section(multiply(left << 1, right, 65535), r, 2)
        assert term & 1
        result ^= term << offset
    return result & 255


def first_step():
    counts = Counter()
    for i in range(32):
        full = completed(i)
        actual = numerator(full, 2, BITS)
        shortened = numerator({j: p for j, p in full.items() if j >= 0}, 2, BITS)
        scale = multiply(grid()[2*i % 32], inverse((full[0], 0))[0], 255)
        for j in range(-4, 4):
            degree = 2*j+1
            offset = j*(j+1)//2
            for r in (0, 1):
                def project(row):
                    part = section(row.get(degree, 0), r, 2) >> offset
                    return multiply(part, scale, 255)
                value = mixed(2*i+j, r)
                assert project(actual) == value
                counts["negative" if j < 0 else "other"] += 1
                counts["cut negative"] += project(shortened) != value
                counts["wrong shift"] += mixed(2*i, r) != value
                counts["only central"] += section(multiply(
                    grid()[(2*i+j) % 32] << 1, grid()[(2*i+j+1) % 32], 65535
                ), r, 2) != value
    for r in (0, 1):
        for gap in (2, 4, 8):
            mask = (1 << gap)-1
            for v in range(32):
                value = mixed(v, r)
                assert (mixed(v+2*gap, r) ^ value ^ (value << (gap//2))) & mask == 0
                assert (mixed(v+4*gap, r) ^ value) & mask == 0
                counts["laws"] += 1
    assert all(counts[key] for key in ("cut negative", "wrong shift", "only central"))
    print("First mixed sequence", dict(counts))


@cache
def lifted(index):
    # The longest four-row check needs 3*16+1 relative digits.
    return eigenpair(index, 49, scaled_table(2*63+50, 49))


@cache
def rescaled(start, bits):
    """Build the product K(t/z), so degree n already has z^n removed."""
    mask = (1 << bits)-1
    get_root = root if bits <= BITS else lifted
    period = BITS if bits <= BITS else 64
    result = {0: 1}
    for sign in (1, -1):
        for j in range((bits+1)//2):
            slope = 2*j+1-sign
            if slope >= bits:
                continue
            index = start+j if sign == 1 else start-j-1
            unit = get_root(index % period)
            if sign < 0:
                unit = power(unit, 3*period-1, bits)
            conjugate = (unit[0] ^ unit[1], unit[1])
            norm = mult(unit, conjugate, mask)[0]
            factor = {0: 1, sign: unit[1] << slope, 2*sign: norm << (2*slope)}
            result = convolve(result, factor, bits)
    return result


@cache
def relative(start, n, width, bits):
    """Compute [t^n]N / z^n directly, including the normalization to d."""
    row = rescaled(start, bits)
    scalar_bits = (bits+width-1)//width
    assert scalar_bits <= 16
    ratio = multiply(grid()[2*start % 32], inverse((row[0], 0))[0], (1 << scalar_bits)-1)
    scale = sum(1 << (width*i) for i in positions(ratio))
    return multiply(numerator(row, width, bits)[n], scale, (1 << bits)-1)


def compensate(word, exponent, bits):
    cubic = power((11, 0), -exponent % (1 << (bits-1).bit_length()), bits)[0]
    return multiply(word, cubic, (1 << bits)-1)


def choose(n, width, delta):
    odd_value = ((-1-delta)*pow(n, -1, width)) % width
    a = (odd_value-1)//2
    if 2*a % 3 == 2:
        a += width//2
    assert 2*a % 3 != 2
    return a


def base(n, width, a):
    return 2*a*a*width+(2*a+1)*n


def changes():
    counts = Counter()
    for n, width in ((1, 8), (1, 16), (13, 16)):
        for gap in (4, 8):
            for tilt in (False, True):
                delta = 4*gap-2 if tilt else gap
                bits = delta+1
                a = choose(n, width, delta)
                assert not tilt or a % 2 == 0
                remainder = base(n, width, a) % width
                assert (remainder+delta) % width == width-1
                for start in range(1+int(tilt)):
                    left = relative(start+a, n, width, bits)
                    right = relative(start+gap+a, n, width, bits)
                    if tilt:
                        right = compensate(right, gap*(2*a*width+n), bits)
                    diff = left ^ right
                    assert diff == (1-start) << delta
                    counts["other parity" if start else "leading"] += 1
                    for r in range(width):
                        observed = section(diff << remainder, r, width)
                        assert observed == (1-start) << ((remainder+delta)//width)
                        counts["sections"] += 1
    for a in (-1, 0, 1):
        for n, width in ((1, 8), (7, 8)):
            offset = base(n, width, a)
            if offset < BITS:
                original = numerator(completed(0), width, BITS)[2*a*width+n]
                scalar = power((completed(0)[0], 0), BITS-width, BITS)[0]
                actual = multiply(original, scalar, (1 << BITS)-1)
                assert actual == relative(a, n, width, BITS-offset) << offset
                counts["column shifts"] += 1
    for j in range(BITS):
        word = reciprocal(BITS).get(-j, 0)
        assert (word >> j & 1) == (j % 3 != 2) and word % (1 << j) == 0
        counts["inverse"] += 1
    print("Deep changes", dict(counts))


def ranks():
    counts = Counter()
    for n, width in ((1, 8), (1, 16), (13, 16)):
        first = choose(n, width, width)
        for stride in (width, 3*width):
            values = [relative(first+j*stride, n, width, 3*width+1)
                      for j in range(4)]
            for r in range(width):
                row = [section(x << (width-1), r, width) for x in values]
                assert all(x < 16 for x in row)
                for j in range(4):
                    assert row[0] & -row[0] == 1 << j
                    row = [x ^ y for x, y in zip(row, row[1:])]
                counts["rank four"] += 1
        if width == 8:
            a = choose(n, width, 4*width-2)
            terms = [compensate(relative(i, n, width, 31), n*i, 31)
                     for i in (a, a+width)]
            for r in range(width):
                assert section((terms[0] ^ terms[1]) << 1, r, width) == 8
                counts["compensated"] += 1
    print("Fixed-start rows", dict(counts))


def production():
    n = 332981293
    width = 1 << 29
    for gap in (width//2, width):
        for tilt in (False, True):
            delta = 4*gap-2 if tilt else gap
            a = choose(n, width, delta)
            order, residue = divmod(base(n, width, a), width)
            assert not tilt or a % 2 == 0
            assert (residue+delta) % width == width-1
            print("Gap, tilted, a, removed order, residue, differing digit",
                  gap, tilt, a, order, residue, (residue+delta)//width)
    # D/M = 2^p. Keep a < 2^b, with 2*a^2+4*a+1 well below 2^p.
    p = 166490622-29
    b = (p-3)//2
    count_log = b-31
    assert 1+2*b <= p-2 and 3*width < 1 << 31
    print("Output log, column bound log, row count log", p, b, count_log)


if __name__ == "__main__":
    first_step()
    projections()
    changes()
    ranks()
    production()
