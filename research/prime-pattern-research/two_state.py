"""Check mixed inverse fibers and the cost of aperiodic two-state witnesses."""

from collections import Counter
from itertools import product
from math import gcd
from time import process_time

import numpy as np

from digit_sieve import M
from modular import correlation


def basis(matrix, p):
    """Select two independent columns and the inverse on two pivot rows."""
    row, col = np.unravel_index(matrix.argmax(), matrix.shape)
    assert matrix[row, col]
    residual = (matrix * matrix[row, col] -
                matrix[:, col, None] * matrix[row, None, :]) % p
    row2, col2 = np.unravel_index(residual.argmax(), residual.shape)
    assert residual[row2, col2]
    left = matrix[:, [col, col2]]
    a, b = left[row]
    c, d = left[row2]
    adjugate = np.array([[d, -b], [-c, a]], dtype=np.int64)
    inverse = adjugate * pow(int(a*d-b*c), -1, p) % p
    right = inverse @ matrix[[row, row2], :] % p
    if not np.array_equal(left @ right % p, matrix):
        return None
    return left, [row, row2], inverse


def determinant(a, b, p):
    def det(z):
        x, y = (a+z*b) % p
        return int(x[0]*y[1] - x[1]*y[0]) % p

    assert any(det(z) for z in range(3))
    return det


def inspect(values, support, p, omega, stats):
    d = len(values)
    order = 2*d
    length = d.bit_length()-1
    cuts = {}
    for j in range(1, length):
        a = 1 << j
        cut = basis(values.reshape(-1, a).T, p)
        if cut is None:
            return
        cuts[j] = cut
    stats["width_two"] += 1
    active = {}
    mixed = {}
    for j in cuts:
        size = order >> j
        active[j] = {e % size for e in support}
        both = {e for e in active[j] if -e % size in active[j]}
        mixed[j] = len(both)//2
        assert 1 <= mixed[j] <= (7 if j >= 2 else d)
        if j >= 2:
            stats["max_mixed"] = max(stats["max_mixed"], mixed[j])
    det = {}
    for j in range(1, length-1):
        prev, rows, inv = cuts[j]
        next_cut = cuts[j+1][0]
        a = 1 << j
        low = inv @ next_cut[rows] % p
        high = inv @ next_cut[[i+a for i in rows]] % p
        assert np.array_equal(prev @ low % p, next_cut[:a])
        assert np.array_equal(prev @ high % p, next_cut[a:])
        det[j] = determinant(low, high, p)
        size = order >> j
        absent = {e for parent in active[j+1] for e in (parent, parent+size//2)
                  if e not in active[j]}
        assert len(absent) <= 2
        assert all(det[j](pow(omega, e*a, p)) == 0 for e in absent)
        stats["missing_children"] += len(absent)
        assert mixed[j] >= 2*mixed[j+1]-2
    for start in support:
        if (d-start) % order not in support:
            continue
        for j in range(2, length-1):
            if mixed[j-1] >= 4:
                assert j < 6
                continue
            root = pow(omega, start << j, p)
            parent_branch = (-root % p, -pow(root, -1, p) % p)
            direct = any(det[j](z) == 0 for z in parent_branch)
            for u in range(4):
                z = pow(omega, (start << (j-1)) + u*order//4, p)
                if any(det[j-1](v) == 0 for v in (z, pow(z, -1, p))):
                    assert z*z % p in (root, -root % p)
                    break
            else:
                assert direct
            stats["power_links"] += 1
            stats["needed_grandchild"] += int(not direct)


def controls(m, p, generator, exhaustive=False):
    order = 1 << m
    d = order//2
    assert p % order == 1 and d*p*p < 1 << 62
    omega = pow(generator, (p-1)//order, p)
    assert pow(omega, d, p) == p-1
    stats = Counter()
    if exhaustive:
        patterns = ({s*j % order for s, j in zip(pattern, range(1, d, 2)) if s}
                    for pattern in product((-1, 0, 1), repeat=d//2))
    else:
        # Extra spectral values in the same fourth-power fibers.
        patterns = [{1, d-1}, {1, d-1, 1+d//2}, {1, d-1, 1+d//2, 1+3*d//2},
                    {1, d-1, 1+d//2, d//2-1}]
    powers = {}
    for support in patterns:
        stats["supports"] += 1
        assert all(-j % order not in support for j in support)
        h = sum((d-j) % order in support for j in support)
        if not h:
            continue
        stats["mixed"] += 1
        coeff = np.zeros(d, dtype=np.int64)
        for j in support:
            if j not in powers:
                powers[j] = np.array([pow(omega, -j*i, p) for i in range(d)])
            coeff += powers[j]
        coeff %= p
        direct, t = correlation(coeff, p)
        assert not direct.any() and t == d*h % p and gcd(t, p) == 1
        inspect(coeff, support, p, omega, stats)
    print("m =", m, dict(stats))


def target():
    # Each pair of sites gives an algebraic lift for one power. A broken
    # link costs (log2 p - 64)/16 bits. Fourteen exact links cost more.
    low = 2*M-1
    per_group = (low-64)//16 + 1
    assert 4**14 // 8 - 3 > per_group
    pairs = len(range(6, M-2, 2))
    groups = pairs//15
    bits = groups * per_group
    seconds = bits / (320_000_000_000 * 8)
    print("Disjoint 30-site stretches, bits each, total bits:", groups, per_group, bits)
    print("Seconds per literal stream, years for equal-size trials:",
          seconds, seconds * 1_539_058 / (365.25*86400))


if __name__ == "__main__":
    start = process_time()
    controls(5, 673, 5, exhaustive=True)
    for args in ((6, 2113, 5), (7, 9601, 13), (8, 36097, 5),
                 (9, 133633, 7), (10, 525313, 5)):
        controls(*args)
    target()
    print("CPU seconds:", process_time() - start)
