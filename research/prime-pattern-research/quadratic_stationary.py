"""Signed contraction of compatible dyadic phases by a stationary lift."""

from collections import Counter
from itertools import product
from time import process_time

from quadratic_gaussian import bilinear
from quadratic_lift import gradient, seeds
from quadratic_middle_bounds import linear_lift
from quadratic_reverse import norm
from root_scale_lattice import exact


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def reduced(histogram, width):
    """Coefficients in the integral basis of a primitive 2*width root."""
    return [histogram[i]-histogram[i+width] for i in range(width)]


def solve(rows, right, modulus):
    (a, b), (c, d) = rows
    e, f = right
    unit = pow(a*d-b*c, -1, modulus)
    return (d*e-b*f)*unit % modulus, (a*f-c*e)*unit % modulus


def chart(point, m, free, bits):
    """Solve the two local equations at fixed b,c and return the tangent rows."""
    delta = (0, free[0], free[1], 0)
    grad = gradient(point)
    precision = 0
    while precision < bits:
        precision = min(bits, max(1, 2*precision))
        current = tuple(x+m*y for x, y in zip(point, delta))
        row = gradient(current)
        errors = -dot(point, delta)-m//2*norm(delta), -dot(grad, delta)-m*bilinear(delta)
        left, right = solve(((current[0], current[3]), (row[0], row[3])),
                            errors, 2**precision)
        delta = (delta[0]+left, *free, delta[3]+right)
    current = tuple(x+m*y for x, y in zip(point, delta))
    return delta, current, gradient(current)


def half_gradient(point, m, twist, y, free, bits):
    delta, current, row = chart(point, m, free, bits)
    pivots = ((current[0], current[3]), (row[0], row[3]))
    residual = tuple(a-twist*b for a, b in zip(y, delta))
    result = []
    for i in (1, 2):
        left, right = solve(pivots, (-current[i], -row[i]), 2**bits)
        result.append((left*residual[0]+right*residual[3]+residual[i]) % 2**bits)
    return tuple(result)


def critical_points(point, m, twist, y, bits, counts):
    if not bits:
        return [(0, 0)]
    if (y[1]+y[3]) % 2:
        return []

    def equations(free, precision):
        counts["gradient calls"] += 1
        a, b = half_gradient(point, m, twist, y, free, precision+1)
        return exact(a, 2), b % 2**precision

    root = (0, 0)
    known = 0
    while known < bits:
        new = min(bits, max(1, 2*known))
        step = 2**known
        base = equations(root, new)
        along_b = equations((root[0]+step, root[1]), new)
        along_c = equations((root[0], root[1]+step), new)
        jacobian = [(exact(b-x, step), exact(c-x, step))
                    for x, b, c in zip(base, along_b, along_c)]
        rhs = tuple(exact(-x, step) for x in base)
        update = solve(jacobian, rhs, 2**(new-known))
        root = tuple(x+step*z for x, z in zip(root, update))
        known = new
    assert equations(root, bits) == (0, 0)
    return [root, (root[0] ^ 2**(bits-1), root[1])]


def contract(point, m, twist, y, ratio, unit, counts):
    """Sparse signed sum in roots of order 2*ratio, relative to the origin phase."""
    assert m >= 8 and m & (m-1) == 0 and twist % 2
    assert tuple(x % 2 for x in point) == (1, 1, 0, 1)
    bits = ratio.bit_length()-1
    assert ratio == 2**bits and bits >= 1 and unit % 2
    low = (bits-1)//2
    high = bits-low
    result = Counter()
    terms = 0
    for a, b in critical_points(point, m, twist, y, low, counts):
        for i, j in product(range(2**(high-low)), repeat=2):
            free = a+(i << low), b+(j << low)
            delta, _, _ = chart(point, m, free, bits)
            value = unit*(2*dot(y, delta)-twist*norm(delta))
            result[value % (2*ratio)] += 2**(2*low)
            terms += 1
    assert terms <= 32
    counts["phase terms"] += terms
    counts["sums"] += 1
    return result


def direct_grid(point, m, twist, y, ratio, unit):
    values = Counter()
    for free in product(range(ratio), repeat=2):
        delta, _, _ = chart(point, m, free, ratio.bit_length()-1)
        exponent = unit*(2*dot(y, delta)-twist*norm(delta))
        values[exponent % (2*ratio)] += 1
    return values


def check_square(hist, ratio, expected):
    square = Counter()
    for x, i in hist.items():
        for y, j in hist.items():
            value = (x-y) % (2*ratio)
            square[value % ratio] += i*j*(1 if value < ratio else -1)
    assert square[0] == expected and all(key == 0 or v == 0 for key, v in square.items())


def scaling():
    m = 8
    y = (3, 1, 5, -1)
    for bits in (3, 4, 5, 6, 7, 16, 32, 64, 128, 256):
        counts = Counter()
        ratio = 2**bits
        h = m*ratio
        start = process_time()
        point = linear_lift(next(seeds(h)), h, -1, 0)
        setup = process_time()-start
        start = process_time()
        result = contract(point, m, 3, y, ratio, -5, counts)
        elapsed = process_time()-start
        check_square(result, ratio, 2*ratio**2)
        direct = None
        if bits <= 7:
            start = process_time()
            exact_sum = direct_grid(point, m, 3, y, ratio, -5)
            direct = process_time()-start
            assert reduced(result, ratio) == reduced(exact_sum, ratio)
        print("Bits, setup, stationary, direct, counts", bits, setup, elapsed, direct, dict(counts))


if __name__ == "__main__":
    scaling()
