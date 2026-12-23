"""Finite Hankel tests for early seeds of the mod-nine ordinary transfer."""

from quadratic_line_radius_strip_singular_grid_nineform import direct, fourier, residue_rows


def shift_one(word, width):
    """Change coordinate Y=1+z, an involution over the binary field."""
    output = 0
    for i in range(width):
        if word >> i & 1:
            subset = i
            while subset:
                output ^= 1 << subset
                subset = (subset-1) & i
            output ^= 1
    return output


def multiply(a, b, width):
    value = 0
    while b:
        bit = b & -b
        value ^= a << (bit.bit_length()-1)
        b ^= bit
    return value % (1 << width)


def inverse(unit, width):
    assert unit & 1
    value = 1
    for j in range(1, width):
        if multiply(value, unit, j+1) >> j:
            value |= 1 << j
    return value


def valuation(value):
    assert value
    return (value & -value).bit_length()-1


def smith(matrix, width):
    rows = [list(row) for row in matrix]
    orders = []
    while rows and rows[0]:
        pivot = min(((valuation(x), i, j) for i, row in enumerate(rows)
                     for j, x in enumerate(row) if x), default=None)
        if pivot is None:
            break
        order, u, v = pivot
        base = rows.pop(u)
        unit = inverse(base.pop(v) >> order, width-order)
        base = [multiply(x >> order, unit, width-order) for x in base]
        for row in rows:
            scalar = row.pop(v)
            if scalar:
                for j, x in enumerate(base):
                    row[j] ^= multiply(x, scalar, width)
        orders.append(order)
    return orders


def binary_rank(matrix, width):
    """Expand the linear map over F2, using a bit per series coefficient."""
    pivots = {}
    mask = (1 << width)-1
    for vector in zip(*matrix):
        for j in range(width):
            value = sum(((x << j) & mask) << (width*i) for i, x in enumerate(vector))
            while value:
                length = value.bit_length()
                if length not in pivots:
                    pivots[length] = value
                    break
                value ^= pivots[length]
    return len(pivots)


def hankel(pairs, columns, start):
    return [[pair[channel] for pair in pairs[j:j+columns]]
            for j in range(start, len(pairs)-columns+1)
            for channel in range(len(pairs[0]))]


def transpose_y(bits, width):
    return sum(((bits >> j) & 1) << (-j % width) for j in range(width))


def span(values):
    space = {0}
    for value in values:
        space.update({x ^ value for x in space})
    return space


def normalize(space, unit, width):
    scale = fast_inverse(unit, width)
    return frozenset(multiply(x, scale, width) for x in space)


def fast_inverse(unit, width):
    # In characteristic two, e=1+u*x goes to e² under x -> u*x².
    assert unit & 1
    value = 1
    precision = 1
    while precision < width:
        precision *= 2
        value = multiply(unit, multiply(value, value, precision), precision)
    return value


def single_step(rows, width):
    def bar(pair):
        a, b = pair
        return a ^ b, b

    def derivative(series):
        odd = series & int('10'*(width//2), 2)
        return odd ^ (odd >> 1)

    def times(x, y):
        return multiply(x, y, width)

    start = width+5
    unsigned, marked = {}, {}
    for k in range(start, start+13):
        unsigned[k] = tuple(shift_one(x, width) for x in fourier(rows[k], k, False))
        marked[k] = tuple(shift_one(x, width) for x in fourier(rows[k], k, True)[2:])
    first = bar(unsigned[start])
    index = next(i for i, x in enumerate(first) if x & 1)
    scale = inverse(first[index], width)
    mu = times(unsigned[start+1][index], scale)
    twisted = bar(marked[start])[index] ^ derivative(first[index])
    nu = times(marked[start+1][index] ^ times(mu, twisted), scale)
    failures = 0
    for k in range(start, start+12):
        a, b = bar(unsigned[k]), bar(marked[k])
        assert tuple(times(mu, x) for x in a) == unsigned[k+1]
        failures += tuple(times(mu, x) for x in b) != marked[k+1]
        expected = tuple(times(mu, y ^ derivative(x)) ^ times(nu, x) for x, y in zip(a, b))
        assert expected == marked[k+1]
    print("Single-step R, mu, nu, failed uncorrected sign", width, hex(mu), hex(nu), failures)


def substitute(poly, exponent, width):
    word = shift_one(poly, width)
    moved = sum(((word >> i) & 1) << (i*exponent % width) for i in range(width))
    return shift_one(moved, width)


def seed_test(values, width):
    classes = {}
    for k in range(164, 180):
        for exponent in range(1, width, 2):
            space = span(substitute(v, exponent, width) for v in values[k])
            for unit in space:
                if unit & 1:
                    key = normalize(space, unit, width)
                    classes.setdefault(key, set()).add(k)
    matches = {}
    for k in range(1, 65):
        space = span(values[k])
        unit = next((x for x in space if x & 1), None)
        if unit is not None:
            found = classes.get(normalize(space, unit, width))
            if found:
                matches[k] = sorted(found)
    print("Stationary signatures, matching seeds", len(classes), matches)


def extended():
    width = 128
    rows = residue_rows(width, 64)
    for signed in (False, True):
        values = [tuple(shift_one(x, width) for x in fourier(rows[k], k, signed))
                  for k in range(1, 65)]
        pairs = [a+b for a, b in zip(values[::2], values[1::2])]
        for start in (0, 4):
            orders = smith(hankel(pairs, 20, start), width)
            print("Extended rank", signed, start, len(orders), orders)


def replay(width):
    length = width+16
    rows = residue_rows(width, length+2*width+4)
    single_step(rows, width)
    if width == 64:
        for k, result in enumerate(direct(width), 1):
            assert result == rows[k]
    for signed in (False, True):
        values = {k: tuple(shift_one(x, width) for x in fourier(row, k, signed))
                  for k, row in rows.items()}
        pairs = [values[k]+values[k+1] for k in range(1, length, 2)]
        for start in (0, 4):
            matrix = hankel(pairs, width//2+1, start)
            orders = smith(matrix, width)
            assert orders == sorted(orders)
            if width <= 32:
                assert binary_rank(matrix, width) == sum(width-v for v in orders)
            print("R, signed, start, nonzero factors, orders",
                  width, signed, start, len(orders), orders)
        differences = [tuple(a ^ b for a, b in zip(values[k], values[k+2*width]))
                       for k in range(1, length+1)]
        print("Agreement with later height at k ≤ R",
              [i+1 for i, row in enumerate(differences[:width]) if not any(row)])
        print("Difference orders",
              [min((valuation(x) for x in row if x), default=width)
               for row in differences[:min(20, width)]])
        if not signed:
            index, seed = next((i, x) for i, x in enumerate(values[2*width]) if x & 1)
            transfer = multiply(values[2*width+2][index], inverse(seed, width), width)
        taps = shift_one(transfer, width)
        reflected = taps ^ transpose_y(taps, width)
        print("Transfer, tap count, first inversion discrepancy",
              hex(transfer), taps.bit_count(),
              valuation(shift_one(reflected, width)) if reflected else None)
        direct_count = swapped_count = doubled_count = 0
        for k in range(2*width, 2*width+length+1):
            moved = tuple(multiply(x, transfer, width) for x in values[k])
            direct_count += moved == values[k+2]
            swapped_count += moved[2:]+moved[:2] == values[k+2]
            doubled_count += tuple(multiply(x, transfer, width) for x in moved) == values[k+4]
        print("Direct, swapped, doubled, total", direct_count, swapped_count, doubled_count, length+1)
        assert direct_count == doubled_count == length+1
        if signed:
            assert not swapped_count
        if width == 64:
            for k in range(164, 180):
                assert values[k] == values[k+16]
            seed_test(values, width)


if __name__ == "__main__":
    single_step(residue_rows(8, 26), 8)
    for size in (16, 32, 64):
        replay(size)
    extended()
