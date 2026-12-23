"""Exact gap constraints for sparse rational Pell representations."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import lcm

from dyadic import B, N_BITS
from literal_check import determinant, eliminate


def threshold(terms, coefficient_bits):
    """Maximum n that could force zero slope on the 2^n coordinate."""
    mass = terms**2 * (4+B) * 2**(2*coefficient_bits)
    gap = mass.bit_length()
    return gap, terms * 2**(terms-1) * (gap-1)


def target_bounds():
    gap, bound = threshold(17, 128)
    assert bound < N_BITS <= threshold(18, 128)[1]
    # At most three rational coefficients per shift. After clearing all
    # denominators each integer coefficient uses at most 3t height factors.
    rational_gap, rational_bound = threshold(12, 3*12*128)
    assert rational_bound < N_BITS
    print("17 integer shifts, gap and exponent bound", gap, bound)
    print("12 rational shifts, gap and exponent bound", rational_gap, rational_bound)


def adjacent_rows(shifts, exponent, gap):
    """Normalize the first shift to zero and link adjacent close monomials."""
    size = len(shifts)
    entries = []
    for i, j in combinations_with_replacement(range(size), 2):
        pair = tuple((i == k) + (j == k) for k in range(1, size))
        for flag in (0, 1):
            power = shifts[i] + shifts[j] + flag*exponent
            entries.append((power, pair + (flag,)))
    entries.sort()
    actual = tuple(x-shifts[0] for x in shifts[1:]) + (exponent,)
    rows = []
    for (low, first), (high, second) in zip(entries, entries[1:]):
        if high-low < gap:
            row = tuple(y-x for x, y in zip(first, second))
            assert sum(a*b for a, b in zip(row, actual)) == high-low
            rows.append(row)
    return rows


def reference_kernel(shifts, exponent, gap):
    """Use all close pairs, unnormalized shifts and rational Gauss–Jordan."""
    entries = []
    for flag in (0, 1):
        for i in range(len(shifts)):
            for j in range(i+1):
                vector = [0]*len(shifts) + [flag]
                vector[i] += 1
                vector[j] += 1
                entries.append((shifts[i]+shifts[j]+flag*exponent, vector))
    rows = [[Fraction(x-y) for x, y in zip(first, second)]
            for (a, first), (b, second) in combinations(entries, 2)
            if abs(a-b) < gap]
    count = len(rows)
    pivots = []
    for column in range(len(shifts)+1):
        index = len(pivots)
        i = next((i for i in range(index, count) if rows[i][column]), None)
        if i is None:
            continue
        rows[i], rows[index] = rows[index], rows[i]
        scale = rows[index][column]
        pivot = [v/scale for v in rows[index]]
        rows[index] = pivot
        for j, row in enumerate(rows):
            if j != index and row[column]:
                rows[j] = [v-row[column]*w for v, w in zip(row, pivot)]
        pivots.append(column)
    if len(shifts) in pivots:
        return count, len(pivots), None
    slopes = [Fraction(0)]*len(shifts) + [Fraction(1)]
    for column, row in zip(pivots, rows):
        slopes[column] = -row[-1]
    scale = lcm(*(v.denominator for v in slopes))
    normalized = [v-slopes[0] for v in slopes[1:-1]] + [slopes[-1]]
    return count, len(pivots), [int(v*scale) for v in normalized]


def minor(rows, columns):
    """Laplace expansion also handles singular and empty cofactors."""
    if not columns:
        return 1
    return sum((-1)**i * rows[0][c] * minor(rows[1:], columns[:i]+columns[i+1:])
               for i, c in enumerate(columns) if rows[0][c])


def check_system(shifts, exponent, gap, counts):
    rows = adjacent_rows(shifts, exponent, gap)
    pair_count, rank, slopes = reference_kernel(shifts, exponent, gap)
    counts["systems"] += 1
    counts["adjacent"] += len(rows)
    counts["all close"] += pair_count
    # Integer elimination retains a row basis and an invertible column minor.
    basis, pivots = [], []
    for row in rows:
        _, columns, dependency = eliminate(basis+[row])
        if not dependency:
            basis.append(row)
            pivots = columns
    last = len(shifts)-1
    assert rank == len(basis)
    assert (last in pivots) == (slopes is None)
    # Sample the full system by its independent rows. Every square minor
    # on these rows excluding the exponent column has the incidence bound.
    for order in range(1, min(rank, last)+1):
        for subset in combinations(basis, order):
            for cols in combinations(range(last), order):
                value = abs(minor(subset, cols))
                assert value <= 2**order
                counts["minors"] += 1
                counts["tight"] += value == 2**order
    if slopes is not None:
        assert slopes[-1] > 0
        assert all(sum(a*b for a, b in zip(row, slopes)) == 0 for row in rows)
        counts["lift"] += 1
        return

    # The r column is a pivot. Verify the actual integer certificate
    # adj(M)[r,:] * basis = det(M) * e_r, including nonpivot columns.
    det = determinant([[row[j] for j in pivots] for row in basis])
    col = pivots.index(last)
    others = pivots[:col] + pivots[col+1:]
    weights = [(-1)**(i+col) * minor(basis[:i]+basis[i+1:], others)
               for i in range(rank)]
    assert det and max(map(abs, weights)) <= 2**(rank-1)
    for j in range(last+1):
        value = sum(w*row[j] for w, row in zip(weights, basis))
        assert value == (det if j == last else 0)
    assert abs(det)*exponent <= sum(map(abs, weights))*(gap-1)
    counts["forced zero"] += 1


def controls():
    counts = Counter()
    for size in range(1, 5):
        for shifts in combinations((0, 1, 3, 7, 15, 31), size):
            for exponent in (9, 13, 17, 31, 67):
                for gap in (2, 4, 8):
                    check_system(shifts, exponent, gap, counts)
    assert counts["systems"] == 840
    print("Pell sparse controls", dict(counts))


if __name__ == "__main__":
    target_bounds()
    controls()
