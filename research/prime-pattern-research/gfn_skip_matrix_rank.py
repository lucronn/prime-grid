"""Test low-bit outer products for the signed generalized Fermat quotient matrix."""

from functools import cache
from itertools import product

from gfn_skip_parity_shift import columns
from gfn_skip_root_lift import CASES, FIELDS, R, center, root_caps


SHIFTS = range(-2, 3)
POWERS = (0, 1, -1, 2, -2, 4, -4, 8, -8, 16, -16, 32, -32)


def binary_rank(matrix):
    basis = {}
    for row in matrix[1:]:
        value = sum(((a-b) & 1) << j for j, (a, b) in enumerate(zip(row, matrix[0], strict=True)))
        while value:
            pivot = value.bit_length()
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


@cache
def masks(m, affine):
    """For each u and target, encode all (x,v) with x+uv=target or just v with uv=target."""
    table = [[0]*m for _ in range(m)]
    for u, x, v in product(range(m), range(m if affine else 1), range(m)):
        table[u][(x+u*v) % m] |= 1 << (x*m+v)
    return table


def options(row, q, m, limits, scale=None):
    """One mask per column and row slope. A scaled column retains its own shift."""
    affine = scale is None
    table = masks(m, affine)
    result = [[] for _ in range(m)]
    for a, limit in zip(row, limits, strict=True):
        bound = R//2-limit+(2 if affine else 0)
        values = [a] if affine else [center(scale*(a+d), q) for d in SHIFTS]
        possible = [[(x+k*q) % m for k in SHIFTS if abs(x+k*q) <= bound] for x in values]
        for out, lookup in zip(result, table, strict=True):
            mask = 0
            for group in possible:
                mask <<= m
                for target in group:
                    mask |= lookup[target]
            out.append(mask)
    return result


def survives(rows, affine, normalize=True):
    """Return existence and the greatest number of compatible consecutive rows."""
    depth = 0

    def visit(i, seen_odd, choices):
        nonlocal depth
        depth = max(depth, i)
        if i == len(rows):
            return True
        for u, row in enumerate(rows[i]):
            if normalize and not seen_odd and u % 2 and u != 1:
                continue
            remaining = [a & b for a, b in zip(choices, row, strict=True)]
            if all(remaining) and visit(i+1, seen_odd or u % 2, remaining):
                return True
        return False

    initial = [-1]*len(rows[0][0])
    if normalize and affine:
        ok = all(rows[0][0]) and visit(1, False, rows[0][0])
    else:
        ok = visit(0, False, initial)
    return ok, depth


def controls():
    for affine in (False, True):
        table = masks(4, affine)
        successes = 0
        for entries in product(range(4), repeat=4):
            matrix = ((0, 0), entries[:2], entries[2:])
            rows = [[[lookup[x] for x in row] for lookup in table] for row in matrix]
            ok, _ = survives(rows, affine)
            assert ok == survives(rows, affine, False)[0]
            successes += ok
        assert 0 < successes < 256
        print("Affine, positive and negative controls", affine, successes, 256-successes)


def audit():
    assert min(FIELDS)*5 > R+4
    caps = list(map(max, *root_caps()))
    paired = [caps[j ^ 1] for j in range(10)]+[0]
    unrestricted = [0]*11
    for point, (shift, d, _) in CASES.items():
        radix = (d << shift)**4
        scales = [[pow(radix, e, q)*pow(2, j, q) % q for q in FIELDS]
                  for e, j in product((-1, 0, 1), POWERS)]
        assert all(all(vector) for vector in scales)
        for multiplier in (1, 3):
            old, new = columns(radix, multiplier)
            matrix = [row[:11] for row in old.matrix]
            rank = binary_rank(matrix)
            assert rank == binary_rank([row[:11] for row in new.matrix]) > 1
            failures = []
            for m, limits in ((4, paired), (8, unrestricted)):
                rows = [options(row, q, m, limits) for row, q in zip(matrix, FIELDS, strict=True)]
                ok, depth = survives(rows, True)
                assert not ok
                failures.append(depth+1)
            for vector in scales:
                rows = [options(row, q, 8, unrestricted, scale)
                        for row, q, scale in zip(matrix, FIELDS, vector, strict=True)]
                assert not survives(rows, False)[0]
            print("Point, multiplier, binary rank, first failed rows, scales",
                  point, multiplier, rank, *failures, len(scales))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable matrix checks")
    controls()
    audit()
