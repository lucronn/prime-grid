"""Finite binary rank checks on folded words of the two-coordinate prime search."""
from collections import Counter

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph
from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, digit, eigenpair, mult, power, scaled_table, translate,
)


def order(pair, precision):
    packed = pair[0] | pair[1]
    return (packed & -packed).bit_length()-1 if packed else precision


def geometry(k0, q, size):
    stride = q*size//2
    assert k0 % stride == 0 and size % q == 0
    n0 = 2*k0+1
    last = k0+stride*size-q//2
    highest = n0*(size-1)-(q-1)+(q+2*stride)*(size*size//2-size+1)
    return stride, last, highest


def cardinal(points, keep, mask):
    """Unnormalized Lagrange polynomial vanishing at all points except keep."""
    coefficients = [(1, 0)]
    for index, point in enumerate(points):
        if index != keep:
            new = [(0, 0)]+coefficients
            for j, value in enumerate(coefficients):
                new[j] = add(new[j], mult(point, value, mask))
            coefficients = new
    return coefficients


def isolate(walks, roots, q, k0, period):
    size = len(roots)
    stride, last, highest = geometry(k0, q, size)
    assert 2*last+1 < len(walks) and highest < period
    mask = (1 << period)-1
    addresses = sum(1 << j for j in range(0, period, q))
    matrix = []
    for a in range(size):
        row = []
        for b in range(size):
            n = 2*k0+1+q*a+2*stride*b
            word = walks[n] & addresses
            row.append((translate(word), 0))
        matrix.append(row)
    slopes = [2*(i//2)+1 for i in range(size)]
    good = range(size)
    left = [power(root, q, period) for root in roots]
    right = [power(root, 2*stride, period) for root in roots]
    rows = [cardinal(left, i, mask) for i in good]
    cols = [cardinal(right, i, mask) for i in good]
    observed = []
    for i, lrow in zip(good, rows):
        cost = sum(min(slopes[i], s) for j, s in enumerate(slopes) if i != j)
        delay = 8 if q == 4 and i//2 % 4 == 2 else 0
        expected = (2*k0+1)*slopes[i]-slopes[i] % q+delay+(q+2*stride)*cost
        for j, rcol in zip(good, cols):
            entry = (0, 0)
            for a, x in enumerate(lrow):
                for b, y in enumerate(rcol):
                    entry = add(entry, mult(mult(x, y, mask), matrix[a][b], mask))
            if i == j:
                assert order(entry, period) == expected
                observed.append((expected, digit(entry, expected)))
                if expected == highest:
                    short_mask = (1 << highest)-1
                    assert not (entry[0] | entry[1]) & short_mask
            else:
                assert order(entry, period) > expected
    assert max(v for v, _ in observed) == highest
    print("q, first and last height, isolated terms", q, k0, last, observed)


def low_blocks():
    table = scaled_table(64, 32)
    stats = Counter()
    for i in range(16):
        gamma = eigenpair(i, 32, table)
        for n in (1, 3):
            residue = (2*i+1)*n % 4
            projected = []
            for part in power(gamma, n, 32):
                poly = part << residue
                # Keep the top partial block during both substitutions.
                full = translate(translate(poly) & 0x111111111)
                blocks = sum((((poly >> j) & 15).bit_count() % 2) << j
                             for j in range(0, 36, 4))
                assert full == blocks
                projected.append(full)
                stats["short mask errors"] += full != translate(translate(poly) & 0x11111111)
            delay = order(projected, 32)
            assert delay == (8 if i % 4 == (2 if n == 1 else 1) else 0)
            if n == 1:
                assert digit(projected, delay) == (3 if delay else 2)
            stats[n, delay] += 1
    assert stats["short mask errors"] > 0
    print("Low blocks", dict(stats))


def addresses_check(walks, h):
    nodes = [START]
    stats = Counter()
    modulus = 1 << (h+2)
    for k in range(13):
        n = 2*k+1
        if n >= h+2:
            parity = Counter(node[2] % modulus for node in nodes)
            for j in range(0, 2 << h, 4):
                w = pow(5, j//2, modulus)
                assert w % 8 == 1
                slot = (walks[n] >> j) & 1
                assert slot == parity[w] % 2
                stats["slots"] += 1
                stats["odd"] += slot
                stats["wrong exponent"] += slot != (parity[5*w % modulus] % 2)
        if k < 12:
            nodes = [step(node, e) for node in nodes for e in (1, -1)]
    assert stats["wrong exponent"]
    print("Folded address check", dict(stats))


def orientation_check():
    """Use arbitrary binary matrices with length-dependent zero padding."""
    def transpose(mat):
        return tuple(sum((row >> j & 1) << i for i, row in enumerate(mat))
                     for j in range(3))

    def dot(a, b):
        return (a & b).bit_count() & 1

    def run(start, end, matrices):
        for mat in matrices:
            start = sum(dot(start, col) << j for j, col in enumerate(transpose(mat)))
        return dot(start, end)

    alphabet = [(1, 6, 4), (7, 5, 5), (4, 3, 1), (6, 2, 7)]
    stats = Counter()
    for k in range(9, 14):
        width = k-2
        for j in range(0, 1 << width, 4):
            word = [alphabet[((k >> i) & 1)*2+((j >> i) & 1)] for i in range(width)]
            expected = run(1, 5, word)
            backward = [transpose(mat) for mat in reversed(word)]
            assert run(5, 1, backward) == expected
            stats["transpositions"] += 1
            stats["reversal alone"] += run(1, 5, reversed(word)) != expected
    assert stats["reversal alone"]
    print("Digit order", dict(stats))


if __name__ == "__main__":
    h = 7
    period = 2 << h
    walks = closed_walks(graph(h), 93)
    addresses_check(walks, h)
    table = scaled_table(54, 50)
    eigenvalues = []
    for i in range(2):
        a, b = eigenpair(i, 50, table)
        s = 2*i+1
        eigenvalues.extend([(a << s, b << s), ((a ^ b) << s, b << s)])
    isolate(walks, eigenvalues, 2, 12, period)
    isolate(walks, eigenvalues, 4, 16, period)
    low_blocks()
    orientation_check()
    first = 166084608
    step_size, last, bound = geometry(first, 4, 8192)
    assert first+2*5907 == 166096422 and bound < 1 << 42
    print("Lag 22", first, last, "step", step_size, "largest order", bound)
