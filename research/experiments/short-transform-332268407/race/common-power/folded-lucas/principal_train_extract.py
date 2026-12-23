"""Extract a scalar or a quadratic trace from eight columns of a modular certificate."""
from collections import Counter
from itertools import combinations

from flint import fmpz_mod_mat, fmpz_mod_ctx

from principal_train_mod import active_example


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def scalar(matrix):
    c = matrix[0, 0]
    return all(matrix[i, j] == (c if i == j else 0) for i in range(matrix.nrows())
               for j in range(matrix.ncols()))


def shifts(p, v, read):
    """Compute multiplication by the rates raised to 1, V/2 and V/4."""
    ctx = fmpz_mod_ctx(p)
    assert v >= 32 and v & (v-1) == 0
    initial = [read(j) for j in range(6)]
    distant = [read(v//4+j) for j in range(2)]

    def row(index, start, length):
        coordinate, delta = divmod(index, 2)
        return [initial[start+delta+j][coordinate] for j in range(length)]

    slots = range(2*len(initial[0]))
    first = fmpz_mod_mat([row(i, 0, 4) for i in slots], ctx)
    reduced, k = first.transpose().rref()
    assert 1 <= k <= 4
    chosen = [next(j for j in slots if reduced[i, j] != 0) for i in range(k)]
    base = fmpz_mod_mat([row(i, 0, k) for i in chosen], ctx)
    inverse = base.inv()
    shift = inverse*fmpz_mod_mat([row(i, 1, k) for i in chosen], ctx)
    shifted = [[distant[i % 2][i//2]] for i in chosen]
    column = inverse*fmpz_mod_mat(shifted, ctx)
    # The shift sends e_j to e_{j+1}, so its powers are determined by column zero.
    columns = [column.entries()]
    for _ in range(1, k):
        column = shift*column
        columns.append(column.entries())
    quarter = fmpz_mod_mat(columns, ctx).transpose()
    return shift, quarter*quarter, quarter


def extract(p, v, read):
    """Assume a prime and a nonzero modular certificate of rank at most two."""
    shift, half, quarter = shifts(p, v, read)
    k = shift.nrows()
    det = shift.det()
    if k % 2:
        return "scalar", int(det), 2*v, "odd"
    if k == 2:
        if half.det() == -1:
            return "scalar", int(det), v, "pair-product"
        return "trace", int(trace(shift)**2/det-2), v, "pair-ratio"

    # Four rates. Choose the first power that separates the two signs.
    if scalar(quarter):
        return "scalar", int(det), v//2, "one-class"
    split = quarter if scalar(half) else half
    total = trace(shift)
    signed = trace(split*shift)
    if trace(split) != 0:
        majority = trace(split)/2
        singleton = (total-signed/majority)/2
        return "scalar", int(singleton), 2*v, "singleton"
    if quarter.det() == -1:
        return "scalar", int(det), v//2, "two-products"
    square = (split*split)[0, 0]
    pair_sum = (total**2+signed**2/square)/4-trace(shift*shift)/2
    return "trace", int(pair_sum**2/det-2), v//2, "two-ratios"


def certify(n, base, kind, value, order):
    """Independent final check over the candidate. Needs no matrix data."""
    if base < 4 or base & (base-1) or not (1 < n < base**3//2):
        return False
    if (n-1) % (base*base) or order < base or order & (order-1):
        return False
    if kind == "scalar":
        return pow(value, order//2, n) == n-1
    if kind != "trace":
        return False
    for _ in range(order.bit_length()-3):
        value = (value*value-2) % n
    return value == 0


def full_examples():
    # These parameters came from a pencil of cubics at a known prime.
    p, base = 12289, 64
    for last, c, e in [(15, 8024, 11887), (19, 1812, 7800), (33, 2638, 5733)]:
        a = active_example(p, 512, 11, c, e, (1, 3, 5, last), base)
        data = extract(p, 128, lambda j: a[4*j:4*j+4])
        assert certify(p, base, *data[:3])
        print("extracted", data)


def exhaustive():
    p, v = 12289, 128
    root = pow(11, (p-1)//(2*v), p)
    rates = [pow(root, j, p) for j in range(1, 33, 2)]
    counts = Counter()
    for size in range(1, 5):
        for subset in combinations(rates, size):
            def read(j):
                # The two coordinates and their shifts give a full Vandermonde.
                return [sum((i+1)*pow(rate, j+offset, p)
                            for i, rate in enumerate(subset)) % p for offset in (0, 2)]

            kind, value, order, branch = extract(p, v, read)
            assert certify(p, v//2, kind, value, order)
            counts[branch] += 1
    print("frequency subsets", sum(counts.values()), dict(counts))
    # Test every scalar and trace residue on smaller composite inputs.
    rejected = 0
    for n in (65, 129, 513):
        base = 8 if n < 256 else 16
        for a in range(n):
            for kind in ("scalar", "trace"):
                assert not certify(n, base, kind, a, base)
                rejected += 1
    print("composite checks rejected", rejected)


if __name__ == "__main__":
    full_examples()
    exhaustive()
