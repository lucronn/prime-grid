"""Exact search for shared symmetric trit / fifth-root coordinate forms."""

from itertools import combinations, combinations_with_replacement, product

import numpy as np
from flint import fmpz_mat


def form(row):
    a, b, c, d = row
    return ((a, b, c, d),
            (b, a-b, d, c-d),
            (c, d, -a-c, -b-d),
            (d, c-d, -b-d, -a+b-c+d))


def evaluate(row):
    x, y, z, t = row
    u, v, w = y+z, x+t, x-z
    return (x, z, u, v, w-t, w+y, v+y, u+t)


def transpose(row):
    a, b, c, d, e, f, g, h = row
    du, dv, dw = c+h, d+g, e+f
    return (a+dv+dw, du+f+g, b+du-dw, dv-e+h)


def units(d):
    return [[int(i == j) for j in range(d)] for i in range(d)]


def weights():
    matrix = fmpz_mat([list(evaluate(x)) for x in units(4)]).transpose()
    assert matrix == fmpz_mat([list(transpose(x)) for x in units(8)])
    equations = list(combinations_with_replacement(range(4), 2))
    rows = fmpz_mat([[x[i]*x[j] for x in matrix.tolist()] for i, j in equations])
    rhs = fmpz_mat([[form(x)[i][j] for x in units(4)] for i, j in equations])
    assert rows.rank() == 8
    left = rows.transpose()
    result = (left*rows).solve(left*rhs)
    assert rows*result == rhs
    numerators = [[int(x) for x in row] for row in result.tolist()]
    assert fmpz_mat(numerators) == result
    return tuple(tuple(row) for row in numerators)


def dictionary():
    candidates = [row for row in product((-1, 0, 1), repeat=4) if next((x for x in row if x), 0) == 1]
    assert len(candidates) == 40
    coordinates = list(combinations_with_replacement(range(4), 2))
    squares = np.array([[row[i]*row[j] for i, j in coordinates] for row in candidates], dtype=np.int32)
    moments = np.array([[form(x)[i][j] for i, j in coordinates] for x in units(4)], dtype=np.int32)
    defects = squares[:, 4:]-squares[:, :4]@moments[:, 4:]
    assert all(np.any(row) for row in defects)
    return candidates, squares, defects


def spans(defects):
    """Annihilate each independent 4-tuple by the dual of its exterior product."""
    pairs = list(combinations(range(6), 2))
    # Two-by-two minors are shared by all pairs of chosen rows.
    first, second = defects[:, None, :], defects[None, :, :]
    wedge = first[..., :, None]*second[..., None, :]-first[..., None, :]*second[..., :, None]
    independent = 0
    selected = set()
    assert np.max(np.abs(defects)) <= 5  # 5! 5^5 bounds all membership determinants.
    for start in range(len(defects)-3):
        tails = np.asarray(list(combinations(range(start+1, len(defects)), 3)))
        i, j, k = tails.T
        a, b = wedge[start, i], wedge[j, k]
        dual = np.zeros((len(i), 6, 6), dtype=np.int32)
        for s, t in pairs:
            x, y, z, w = (r for r in range(6) if r not in (s, t))
            minor = (a[:, x, y]*b[:, z, w]-a[:, x, z]*b[:, y, w]+a[:, x, w]*b[:, y, z]
                     +a[:, y, z]*b[:, x, w]-a[:, y, w]*b[:, x, z]+a[:, z, w]*b[:, x, y])
            dual[:, s, t] = (-1)**(s+t+1)*minor
            dual[:, t, s] = -dual[:, s, t]
        valid = np.any(dual, axis=(1, 2))
        independent += int(valid.sum())
        membership = ~np.any(dual@defects.T, axis=1)
        for mask in membership[valid & (membership.sum(axis=1) >= 8)]:
            selected.add(tuple(map(int, np.flatnonzero(mask))))
    return independent, selected


def report():
    rows, squares, defects = dictionary()
    independent, subsets = spans(defects)
    plans = []
    for indices in sorted(subsets):
        assert fmpz_mat(defects[list(indices)].tolist()).rank() == 4
        if fmpz_mat(squares[list(indices)].tolist()).rank() == 8:
            plans.append([rows[j] for j in indices])
    print("Independent bases, full subsets, valid plans", independent, len(subsets), len(plans))
    assert (independent, len(subsets), len(plans)) == (90_960, 65, 21)
    chosen = set(zip(*(evaluate(x) for x in units(4))))
    assert any(chosen <= set(plan) for plan in plans)
    print("Plan sizes, direct coordinates", [(len(plan), sum(sum(map(abs, v)) == 1 for v in plan))
                                             for plan in plans])
    print("Moment to diagonal weights", weights())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact span checks")
    report()
