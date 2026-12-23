"""Square spectral tilts, transverse trace rows and true even ray slots."""

from math import gcd

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, determinant, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import even, multiply, positions, square
from quadratic_line_radius_strip_singular_grid_cmphase import response
from quadratic_line_radius_strip_singular_grid_cmraysection import ord_z, rank
from quadratic_line_radius_strip_singular_grid_cmslope import (
    eigenpair, mult, normalized_residual, power, scaled_table, translate,
)


def seeds():
    coefficients = [translate(word) for word in determinant(graph(3))]
    for i, expected in enumerate(((14, 9), (2, 1))):
        safe = min(max(16, (j*j+1)//2)+2*i*(i+1)-(2*i+1)*j for j in range(9))
        assert safe >= 4
        lifts = [(a, b) for a in range(0, 16, 2) for b in range(1, 16, 2)
                 if normalized_residual(coefficients, i, (a, b), 4) == (0, 0)]
        assert lifts == [expected]
        print("Cone seed, precision, lift", i, safe, lifts)


def split(value):
    return even(value), even(value >> 1)


def adjacent(roots):
    checks = 0
    for j in range(25, 48, 2):
        pairs = [split(power(root, j, 32)[1]) for root in roots[16:]]
        for (a, b), (c, d) in zip(pairs, pairs[1:]):
            determinant = multiply(a, d, 65535) ^ multiply(b, c, 65535)
            assert ord_z(determinant) == 1
            checks += 1
    print("Fresh adjacent determinants", checks)


def loss(n, t):
    return n*t-(t+1)**2//2


def coordinates(value, seed):
    """Use the seed's unit coordinate and divide its transverse determinant by w."""
    a, b = split(value)
    c, d = split(seed)
    main = a if c & 1 else b
    cross = (b if c & 1 else 0) ^ (a if d & 1 else 0)
    assert cross & 1 == 0
    seed_cross = (d if c & 1 else 0) ^ (c if d & 1 else 0)
    odd = (cross >> 1) ^ (main if seed_cross & 2 else 0)
    return main, odd


def even_projection(value, bits):
    """Even coefficients of value divided by 1+z."""
    mask = (1 << bits)-1
    return even(multiply(value, mask, mask))


def matrix_rank(rows, digits):
    mask = (1 << digits)-1
    columns = []
    for col in zip(*rows):
        for k in range(digits):
            columns.append(sum(((word << k) & mask) << (i*digits) for i, word in enumerate(col)))
    return rank(columns)


def system(n, roots, digits=8):
    period = 1 << (2*n*(n+1)).bit_length()
    free = [x*pow(n, -1, period) % period for x in range(n)]
    classes = list(range(n))+free[1:]
    reflected = [period-1-t for t in classes]
    losses = [loss(n, t) for t in range(n)]+[0]*(n-1)
    assert len(set(classes+reflected)) == 4*n-2
    assert 2*max(losses) == (n-1)**2
    rows = []
    for a in range(1, (n+1)//2):
        j = n-2*a
        seed = power(roots[0], j, 32)[1]
        main, odd = [], []
        for t, other, debt in zip(classes, reflected, losses):
            delay = j*t-debt+2*a*(a-1)
            assert j*other-debt+2*a*(a-1) >= digits
            assert delay >= 0 and (delay == 0) == (2*a-2 <= t <= 2*a)
            first, second = coordinates(power(roots[t % 32], j, 32)[1], seed)
            assert first & 1 and (second & 1) == t % 2
            main.append(first << delay if delay < digits else 0)
            odd.append(second << delay if delay < digits else 0)
        rows.extend((main, odd))
    for start in free:
        row = []
        for t, other, debt in zip(classes, reflected, losses):
            delay = n*((t-start) % period)-debt
            assert n*((other-start) % period)-debt >= digits
            assert delay >= 0 and (delay == 0) == (start == t)
            trace = power(roots[t % 32], n, 32)[1]
            row.append(even_projection(trace, 32) << delay if delay < digits else 0)
        rows.append(row)
    good = matrix_rank(rows, digits)
    assert good == digits*(2*n-1)
    for index in range(1, n-1, 2):
        rows[index] = [x << 1 for x in rows[index]]
    bad = matrix_rank(rows, digits)
    assert good-bad == (n-1)//2
    print("Length, period, full rank, unnormalized rank", n, period, good, bad)


def actual(n, roots, walks):
    trace = [power(gamma, n, 32)[1] for gamma in roots]
    ones = nonunits = 0
    for x in range(n):
        start = x*pow(n, -1, 32) % 32
        tail = 0
        for offset in range(0, 32, 2*n):
            tail ^= trace[(start+offset//(2*n)) % 32] << offset
        word = translate((tail << (n+2*x)) & 0xffffffff)
        if x == 0:
            assert word == walks[n]
        projection = even_projection(tail, 32)
        target = (31-n-2*x)//2
        for r in range(0, 32, 2):
            multiplier = translate(1 << (-r//2 % 16))
            bit = multiply(projection, multiplier, 65535) >> target & 1 if target >= 0 else 0
            assert bit == word >> r & 1
            ones += bit
            nonunits += x > 0 and gcd(x, n) > 1
    print("Length, true even slots, ones, nonunit slots", n, 16*n, ones, nonunits)


def reflect(word):
    return translate(sum(1 << (-r % 32) for r in positions(translate(word))))


def nonlinear(roots):
    n, start, digits = 5, 10, 10
    mask = (1 << digits)-1
    variable_mask = (1 << 32)-1

    def residual(h, linear):
        values = []
        absolute_mask = (1 << 42)-1
        for a in (1, 2):
            j = n-2*a
            total = 0
            for t, entry in enumerate(h):
                drop = start-loss(n, t)
                delta = square(entry << drop, absolute_mask)
                factor = delta if linear else power((1 ^ delta, 0), j, 42)[0] ^ 1
                value = power(roots[t], j, 32)[1]
                total ^= multiply(value, factor, absolute_mask) << (2*j*t)
            shift = 2*(start-2*a*(a-1))
            assert total % (1 << shift) == 0
            main, odd = coordinates(total >> shift, power(roots[0], j, 32)[1])
            values.extend((main & mask, odd & mask))
        return values

    def solve(linear):
        h = [1, 0, 0, 0, 0]
        for k in range(digits):
            main1, odd1, main2, odd2 = residual(h, linear)
            h[1] ^= odd1 & (1 << k)
            h[2] ^= (main1 ^ odd1) & (1 << k)
            h[3] ^= odd2 & (1 << k)
            h[4] ^= (main2 ^ odd2 ^ main1 ^ odd1) & (1 << k)
        assert not any(residual(h, linear))
        return h

    failed = residual(solve(True), False)
    assert any(failed)
    solution = solve(False)
    print("Linear residuals under full equations, nonlinear solution", failed, solution)
    for i, coefficient in enumerate(solution):
        factor = 1 ^ square(coefficient << (start-loss(n, i)), variable_mask)
        other = power((reflect(factor), 0), 31, 32)[0]
        left = mult(roots[i], (factor, 0), variable_mask)
        right = mult(roots[31-i], (other, 0), variable_mask)
        for changed, plain in ((left, roots[i]), (right, roots[31-i])):
            assert response(changed, 32) == response(plain, 32)
        conjugate = reflect(left[0] ^ left[1]), reflect(left[1])
        assert mult(conjugate, right, variable_mask) == (translate(1 << (2*i+1)), 0)


if __name__ == "__main__":
    seeds()
    table = scaled_table(96, 32)
    roots = [eigenpair(i, 32, table) for i in range(32)]
    adjacent(roots)
    walks = closed_walks(graph(4), 25)
    for length in (5, 7, 11, 13, 25):
        system(length, roots)
        actual(length, roots, walks)
    nonlinear(roots)
