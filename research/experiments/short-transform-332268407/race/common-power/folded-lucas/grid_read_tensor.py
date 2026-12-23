"""Binary matricization ranks in the cubic theta tower, with and without reductions."""

from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx

from grid_read_cube import build, coordinates


DEPTHS = (209_590_335, 209_590_340)


def positions(bits):
    while bits:
        i = bits.bit_length() - 1
        yield i
        bits ^= 1 << i


def basis(vectors, width):
    """Exact GF(2) row elimination. A packed integer represents one row."""
    pivots = {}
    for v in vectors:
        while v:
            i = v.bit_length()-1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
        if len(pivots) == width:
            return list(pivots.values())
    # Clear pivot columns above each leading bit to speed up later contractions.
    for i in sorted(pivots):
        for j in pivots:
            if j > i and (pivots[j] >> i) & 1:
                pivots[j] ^= pivots[i]
    return list(pivots.values())


def apply(rows, vector):
    result = 0
    for i in positions(vector):
        result ^= rows[i]
    return result


def transpose(rows):
    out = [0] * len(rows)
    for i, row in enumerate(rows):
        for j in positions(row):
            out[j] |= 1 << i
    return out


def phi_times(bits):
    return (bits << 1) ^ (bits << 2) ^ (bits << 3)


def interior(h):
    """Generate five transition matrices for each parity of the site index."""
    inverse = pow(3, -1, h)
    families = []
    for even in (False, True):
        matrices = [[0]*h for _ in range(5)]
        power = 1
        for c in range(h):
            polynomial = power << 2
            if even:
                polynomial ^= power << 1
            for e in positions(polynomial):
                b = (e-2)*inverse % h
                y = 2+(e-2-3*b)//h
                assert 0 <= y <= 4
                matrices[y][c] |= 1 << b
            # Output digit 2 is unit triangular, so full spans persist.
            assert matrices[2][c].bit_length() == c+1
            power = phi_times(power)
        families.append(matrices)
    return families


def terminal(h, d):
    """The three possible last exponents after a carry word."""
    adjustment = 3 if d % 2 else 1
    final = ((pow(3, -d, 8*h) - adjustment) % (8*h)) // 8
    result = [0, 0, 0]
    power = 1
    for c in range(h):
        polynomial = power if d % 2 else power ^ (power << 1)
        for y in range(3):
            if (polynomial >> (h*y+final)) & 1:
                result[y] |= 1 << c
        power = phi_times(power)
    return result


def propagate(space, matrices, first_even, h, limit):
    """Number of interior sites needed to span the full carry space."""
    space = basis(space, h)
    for count in range(limit+1):
        if len(space) == h:
            return count
        if count == limit:
            break
        choices = matrices[(first_even+count) % 2]
        space = basis((apply(mat, v) for mat in choices for v in space), h)
    raise AssertionError("Carry span was not full at the claimed cut")


def actual():
    for r in range(1, 12):
        h = 1 << r
        forward = interior(h)
        left = propagate([1 << pow(3, -1, h)], forward, 0, h, 7)
        dual = [[transpose(mat) for mat in family] for family in forward]
        right = []
        for d in DEPTHS:
            count = propagate(terminal(h, d), dual, (d-1) % 2, h, 6)
            right.append(1+count)
            assert left+right[-1] <= d
        print("Steps, rank, left sites, right sites", r+3, h, left, *right)


def reduce_right(v, d):
    """Replace x_i³ by phi(x_(i+1)), retaining all degrees on x_d."""
    axis = 5
    for i in range(1, d):
        next_size = 5 if i < d-1 else 3
        low = 3**(i-1)
        high = v.size // (axis * low * next_size)
        width = next_size + 3*((axis-1)//3)
        result = np.zeros((high, width, axis, low), np.uint8)
        result[:, :next_size] = v.reshape(high, next_size, axis, low)
        for e in range(axis-1, 2, -1):
            for t in (1, 2, 3):
                result[:, t:, e-3] ^= result[:, :-t, e]
        v = result[:, :, :3].copy()
        axis = width
    return v


def reduce_left(v, d):
    """Replace x_i³ by x_(i-1)³+x_i+x_i², grouping x_0 in multiples of three."""
    axis = 3
    for i in range(d, 0, -1):
        previous = 5 if i > 1 else 1
        low = 5**max(0, i-2)
        high = 3**(d-i)
        step = 3 if i > 1 else 1
        width = previous + step*((axis-1)//3)
        result = np.zeros((high, axis, width, low), np.uint8)
        result[:, :, :previous] = v.reshape(high, axis, previous, low)
        for e in range(axis-1, 2, -1):
            result[:, e-1] ^= result[:, e]
            result[:, e-2] ^= result[:, e]
            result[:, e-3, step:] ^= result[:, e, :-step]
        v = result[:, :3].copy()
        axis = width
    return v


def rank(matrix):
    if matrix.shape[0] > matrix.shape[1]:
        matrix = matrix.T
    packed = np.packbits(matrix, axis=1, bitorder="little")
    return len(basis((int.from_bytes(row.tobytes(), "little") for row in packed),
                     matrix.shape[1]))


def verify_histories(v, d, r):
    """Form the entire coefficient tensor from local carry maps at small depth."""
    h = 1 << r
    matrices = interior(h)
    partial = [1 << pow(3, -1, h)]
    for i in range(1, d):
        partial = [apply(mat, a) for mat in matrices[1-i%2] for a in partial]
    full = [(a & b).bit_count() % 2 for b in terminal(h, d) for a in partial]
    assert np.array_equal(v, full)


def dense_checks(step):
    comparisons = 0
    for d in range(3, 10):
        v = coordinates(d)[0].copy()
        exponents = np.array([16, 1], np.int32)
        last = 0
        for t in (4, 7, 10, 14):
            step(v, len(v), 3**d, exponents, t-last)
            last = t
            if d <= 6 and t <= 10:
                verify_histories(v, d, t-3)
                comparisons += v.size
            if t == 4 and d % 4 in (0, 3):
                left = reduce_left(v, d)
                right = reduce_right(v, d)
                for j in range(3, d):
                    target = d-j+1 if d % 2 == 0 else max(2, d-j)
                    assert rank(left.reshape(3**(d-j), -1)) == target
                    assert rank(right.reshape(-1, 3**j)) == j+2
            if d == 9:
                left = reduce_left(v, d)
                right = reduce_right(v, d)
                ranks = [(rank(v.reshape(-1, 5**j)),
                          rank(left.reshape(3**(d-j), -1)),
                          rank(right.reshape(-1, 3**j))) for j in (4, 5)]
                print("Depth 9 steps, cuts 4 and 5 (raw, left, right)", t, *ranks)
    print("Dense agreement, individual entries", comparisons)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    with TemporaryDirectory() as folder:
        dense_checks(build(folder))
    actual()
    print("CPU seconds excluding compilation", round(process_time()-start, 3))
