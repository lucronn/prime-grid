"""Newton interpolation in fourth powers, with two independent denominator checks."""
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply
from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, digit, eigenpair, mult, power, scaled_table,
)

BITS = 64
MASK = (1 << BITS)-1
TILT = 11


def order(value):
    union = value[0] | value[1]
    return (union & -union).bit_length()-1 if union else BITS


def compare(sequence, base, exponent, limit):
    # Two ways to compute v(z^d_k [u_i,...,u_{i+k}]S).
    # Keep more digits for evaluating nodes before removing their common powers.
    nodes = [power((base, 0), i*exponent, 2*BITS)[0] for i in range(len(sequence))]
    direct = formal = sequence
    orders = []
    total = 0
    checks = 0
    for k in range(1, limit+1):
        drop = exponent*(k & -k)
        total += drop-exponent
        assert drop <= BITS and total < BITS
        updated = []
        for i, (x, y) in enumerate(zip(direct, direct[1:])):
            gap = nodes[i] ^ nodes[i+k]
            assert gap & -gap == 1 << drop
            inverse = power(((gap >> drop) & MASK, 0), BITS-1, BITS)
            updated.append(mult(add(x, y), inverse, MASK))
        direct = updated
        factor = (nodes[k-1] & MASK, 0)
        formal = [add(mult(x, factor, MASK), y) for x, y in zip(formal, formal[1:])]
        assert [order(x) for x in formal] == [order(x) for x in direct]
        assert all(order(x) < BITS for x in direct)
        orders.append([order(x)-total for x in direct])
        checks += len(direct)
    return orders, checks


def jets(roots):
    for gap, starts in ((2, [0]), (4, [0, 1, 2, 3]), (8, [0, 1])):
        for i in starts:
            ratio = mult(roots[i+gap], power(roots[i], 3*BITS-1, BITS), MASK)
            assert mult(ratio, roots[i], MASK) == roots[i+gap]
            error = add(ratio, (1, 0))
            target_order = 4 if gap == 2 else 4*gap-2
            assert order(error) == target_order
            assert digit(error, 4*gap-1) == int(gap != 4)
            print("Gap, index, first degree, last two digits",
                  gap, i, order(error), digit(error, 4*gap-2), digit(error, 4*gap-1))


def eighth_polynomial():
    """Coefficients in the shift, each a polynomial in t through degree seven."""
    coeff = [1]
    for j in range(8):
        weight = power((3, 0), j, 8)[0]
        updated = [0]+coeff
        for k, value in enumerate(coeff):
            updated[k] ^= multiply(value, weight, 255)
        coeff = updated
    expected = [0]*9
    for degree, indices in ((0, (0, 8)), (4, (0, 4)), (6, (2, 6)), (7, (1, 3, 5, 7))):
        for index in indices:
            expected[index] ^= 1 << degree
    assert coeff == expected


def varied_units(roots):
    checked = 0
    mask = (1 << 32)-1
    for base in ((3, 0), (1, 2), (7, 6)):
        for shift in range(1, 10):
            ratio = (1, 1 << shift)
            for stride, parity in ((1, 0), (2, 0), (2, 1)):
                initial = roots[parity]
                inverse = power(initial, 95, 32)
                data = []
                for j, root in enumerate(roots[parity:10:stride]):
                    value = mult(root, inverse, mask)
                    data.append(mult(value, power(ratio, j, 32), mask))
                for k in range(8//stride):
                    factor = power(base, 4*stride*k, 32)
                    data = [add(y, mult(factor, x, mask)) for x, y in zip(data, data[1:])]
                if stride == 1:
                    assert digit(data[0], 31) == 1
                else:
                    assert data[0] != (0, 0)
                checked += 1
    print("Changed parameters", checked)


if __name__ == "__main__":
    eighth_polynomial()
    table = scaled_table(97, BITS)
    gammas = [eigenpair(i, BITS, table) for i in range(16)]
    count = 0
    for unit, base in ((TILT, 3), (TILT, TILT), (3, 3)):
        seq = [mult(g, power((unit, 0), (-i) % BITS, BITS), MASK)
               for i, g in enumerate(gammas)]
        vals, seen = compare(seq, base, 4, 11)
        count += seen
        assert all(len(set(row)) == 1 for row in vals)
        print("Unit, base, full-grid orders", unit, base, [row[0] for row in vals])
        if unit == TILT:
            if base == 3:
                jets(seq)
                varied_units(seq)
            for parity in (0, 1):
                vals, seen = compare(seq[parity::2], base, 8, 7)
                count += seen
                assert all(len(set(row)) == 1 for row in vals)
                print("Parity, orders", parity, [row[0] for row in vals])
    print("Independent order comparisons", count)
