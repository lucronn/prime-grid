"""Reflection test for the first slope error after the even section."""

from quadratic_line_radius_strip_singular_grid_cmcubic import ALT, START
from quadratic_line_radius_strip_singular_grid_cmcutpair import times_y
from quadratic_line_radius_strip_singular_grid_cmdyadic import positions
from quadratic_line_radius_strip_singular_grid_cmnextdigits import quotient
from quadratic_line_radius_strip_singular_grid_cmphase import derivative, raw_change, response, times_y as linear
from quadratic_line_radius_strip_singular_grid_cmslope import add, digit, eigenpair, mult, power, scaled_table


def project(poly, precision):
    return (poly ^ linear(derivative(poly))) & ((1 << precision)-1)


def norm_order(value, precision):
    if not value:
        return precision
    return (value & -value).bit_length()-1


def reflect(pair, precision):
    """Conjugate coefficients and send z to z/(1+z)."""
    def substitute(poly):
        result = 0
        for k in positions(poly):
            if k < precision:
                result ^= times_y(1 << k, -k, precision)
        return result
    a, b = pair
    return substitute(a ^ b), substitute(b)


def inspect(gap):
    precision = 2*gap+6
    bits = 8*gap-2+precision
    period = 1 << (bits-1).bit_length()
    indices = {a+b for a in range(-1, 3) for b in (0, gap, 2*gap)}
    table = scaled_table(2*max(indices)+bits+1, bits)
    roots = {i: eigenpair(i, bits, table) for i in indices if i >= 0}
    inverse = power(reflect(roots[0], bits), 3*period-1, bits)
    roots[-1] = tuple(linear(v) & ((1 << bits)-1) for v in inverse)
    mask = (1 << precision)-1
    data = {}
    for i in (-1, 0):
        h = response(roots[i], precision)
        for step in (gap, 2*gap):
            h = add(h, quotient(roots[i], roots[i+step], step, precision))
        data[i] = tuple(project(p << 1, precision) for p in mult(roots[i], h, mask))
    factor = power(roots[0], 3*period-2, precision)
    scaled = tuple(times_y(v, -4, precision) for v in mult(data[0], factor, mask))
    error = add(reflect(data[-1], precision), scaled)
    assert norm_order(error[0] | error[1], precision) == 2*gap+2
    assert digit(error, 2*gap+2) == 3
    print("Gap, reflected obstruction, K orders and leading digits", gap, 2*gap+2,
          [(norm_order(a | b, precision), digit((a, b), norm_order(a | b, precision)))
           for a, b in data.values()])

    results = {}
    for n in (7, 13, 19, START, ALT):
        changes = {}
        for i in range(-1, 3):
            changes[i] = (raw_change(roots, i, n, gap, precision)
                          ^ raw_change(roots, i, n, 2*gap, precision))
        tails = {}
        for i in (-1, 0, 1):
            delta = changes[i]
            if 2*n < precision:
                delta ^= changes[i+1] << (2*n)
            tails[i] = project(delta << 1, precision)
        for i in (-1, 0):
            factor = power(roots[i], (n-1) % (3*period), precision)
            predicted = mult(factor, data[i], mask)[1]
            adjacent = tails[i+1] << (2*n) if 2*n < precision else 0
            assert (tails[i] ^ adjacent) & mask == predicted
        results[n] = [norm_order(tails[i], precision)//2 for i in (-1, 0, 1)]
    print("Compressed slope orders, capped at", precision//2, results)
    for n, m in ((7, 13), (13, 19), (START, ALT)):
        loss = (m-n) & -(m-n)
        if 2*gap+2+loss < precision:
            assert min(results[n]+results[m]) <= gap+1+loss//2


if __name__ == "__main__":
    for gap in (4, 8):
        inspect(gap)
