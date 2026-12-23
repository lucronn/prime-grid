"""Exact rank bounds for signed lifts in the common-multiplier fold."""

from itertools import permutations
from math import isqrt, lcm, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly
import numpy as np

from grid_proth_windows import COUNT, exclusions, updated_mask
from proth_binary_interval import LIMIT, POWER, offset
from proth_interval_nodes import interval

PRIME = 2917
SIDE = 2384
FIRST = -5 * pow(6, -1, PRIME) % PRIME
ROWS = (COUNT-FIRST)//PRIME
SPLIT = 166_096_448


def boards():
    """Reserve each diagonal first, then match remaining slots by residue."""
    p = PRIME
    assert fmpz(p).is_prime() and p*p > COUNT and ROWS < p-1
    mask = updated_mask()
    rows = np.arange(ROWS)
    diagonal = FIRST + p*rows
    good = offset(diagonal) % (p*p) != 0
    chosen = rows[good & mask[diagonal]]
    capacities = np.bincount(np.flatnonzero(mask) % p, minlength=p)
    assert len(chosen) == 2443 and capacities.min() == SIDE
    print("Original diagonal choices, minimum bucket", len(chosen), capacities.min())
    chosen = chosen[:SIDE]
    labels = FIRST + (p-1)*chosen[:, None] + chosen
    missing = ~mask[labels]
    assert not missing.diagonal().any()
    print("Original holes, fraction moved", missing.sum(), missing.mean())
    # Retain every present cell. Original indices are distinct because
    # each column offset is smaller than the row stride.
    free = mask.copy()
    free[labels] = False
    spare = np.flatnonzero(free)
    supply = np.bincount(spare % p, minlength=p)
    demand = np.bincount(labels[missing] % p, minlength=p)
    assert (supply >= demand).all()
    del labels, missing, spare, free

    # For each additional layer find a fully affine subboard by deleting
    # endpoints of forbidden pairs in increasing initial degree order.
    keys = exclusions()[:, 0].astype(np.int64)
    sizes = []
    for t in range(1, 32):
        holes = np.unique(keys[keys//COUNT == t] % COUNT)
        assert COUNT//p - np.bincount(holes % p, minlength=p).max() >= SIDE
        usable = good & ~np.isin(diagonal, holes)
        assert usable.sum() >= SIDE
        i, j = divmod(holes - FIRST, p-1)
        inside = (0 <= i) & (i < ROWS) & (j < ROWS)
        edges = list(zip(i[inside].tolist(), j[inside].tolist()))
        neighbors = [set() for _ in rows]
        for a, b in edges:
            neighbors[a].add(b)
            neighbors[b].add(a)
        selected = set()
        for a in sorted(np.flatnonzero(usable).tolist(), key=lambda v: len(neighbors[v])):
            if selected.isdisjoint(neighbors[a]):
                selected.add(a)
        assert all(a not in selected or b not in selected for a, b in edges)
        sizes.append(len(selected))
    print("Extra affine sizes, min and max", min(sizes), max(sizes))
    return min(sizes)


def defect_bound(side, degree, denominator_bits=0):
    """Compare the upper bit budget of the resultant to its forced valuation."""
    entry_bits = 3 + 26*max(3, degree+1) + denominator_bits
    bits = side.bit_length()
    height = 52*side**2 + side*(entry_bits + bits)
    budget = (2*side-1)*(height+2*bits+1)
    defect = (1 + isqrt(1 + 4*(budget//POWER)))//2
    assert defect*(defect-1)*POWER <= budget < defect*(defect+1)*POWER
    return defect


def estimates(affine):
    h = interval()[0]
    assert h.bit_length() == 145_228_641 and LIMIT < 1 << 26
    width = h.bit_length()-1 + POWER
    assert 3**1000 < 2**1585 and 2*SPLIT > POWER
    for bits in (28, 29, 30, 34, 37, 38):
        k = int(h >> (h.bit_length()-bits))
        height = 2*SPLIT + (1585*k+999)//1000
        degree = height//width
        assert 1 <= degree and height < (degree+1)*width
        defect = defect_bound(affine, degree)
        print("Prefix bits, k, J, affine defect, rank lower bound",
              bits, k, degree, defect, affine - defect - (degree-1))
        if bits == 29:
            assert k == 365_764_697 and degree == 2
            for w in (0, 4096, 65_536, 1_048_576):
                defect = defect_bound(SIDE, degree, w)
                print("Denominator bits, defect, rank sum", w, defect, SIDE-defect)


def determinant(a, w, q):
    """Clear all denominators and form the determinant polynomial directly."""
    r = len(a)
    product = prod(z*z for row in a for z in row)
    result = fmpz_poly()
    for perm in permutations(range(r)):
        inversions = sum(v > u for i, v in enumerate(perm) for u in perm[i+1:])
        term = fmpz_poly([(-1)**inversions*product//prod(a[i][j]**2 for i, j in enumerate(perm))])
        for i, j in enumerate(perm):
            term *= q[i][j]*fmpz_poly([w[i][j], a[i][j]])
        result += term
    return result


def controls():
    """Check actual short folds and planted rank losses, including repeated roots mod 2."""
    p, r = 7, 4
    first = -5*pow(6, -1, p) % p
    a = [[offset(first+(p-1)*i+j) for j in range(r)] for i in range(r)]
    assert len({a[i][i]//p % p for i in range(r)}) == r
    assert all(a[i][i] % (p*p) for i in range(r))
    limit = a[-1][-1]
    h = lcm(*(i for i in range(1, limit+1, 2) if i % 3))**2
    m = (h.bit_length()+2*limit.bit_length()+4) | 1
    split = (m + h.bit_length() + 2*limit.bit_length()+3)//2
    q = [[1+i+j for j in range(r)] for i in range(r)]
    q[-1][-1] += 1
    checked = 0
    for layer in (0, 1, 31):
        y = h << (m+2*layer)
        for k in (1, y.bit_length()-30):
            z = 3**k << (2*split + 4*layer)
            assert z < y**3
            c, t = -(z//y), z//(y*y)
            for lift in (-1, 0, 1):
                w = []
                mat = []
                for i, row in enumerate(a):
                    w.append([])
                    mat.append([])
                    for j, label in enumerate(row):
                        n = 1+y//label
                        x = z*pow(label**2, -1, n) % n + lift*n
                        assert abs(x) < y
                        d, rem = divmod(label**2*x-z, n)
                        rest = d-c*label-t*label**2
                        assert not rem and abs(rest) < 4*label**3
                        assert (label**2*(x-t)-rest-c*label) % (1 << m) == 0
                        w[-1].append(rest)
                        mat[-1].append((x-t)*q[i][j])
                f = determinant(a, w, q)
                assert f.degree() == r
                assert all(f[i] % p**i == 0 for i in range(r+1))
                reduced = fmpz_poly([f[i]//p**i for i in range(r+1)])
                assert reduced.resultant(reduced.derivative()) % p != 0
                matrix = fmpz_mat(mat)
                assert matrix.rank() == r
                cleared = prod(label**2 for row in a for label in row)*matrix.det()
                assert (f(c)-cleared) % (1 << m) == 0
                checked += 1
    for defect in range(1, r+1):
        w = []
        for i, row in enumerate(a):
            w.append([])
            for j, label in enumerate(row):
                value = label**2*int(i == j and i >= defect)-13*label
                value += ((-1-value)*pow(2**m, -1, p) % p) << m
                w[-1].append(value)
        f = determinant(a, w, q)
        resultant = int(f.resultant(f.derivative()))
        assert resultant and resultant % (1 << (m*defect*(defect-1))) == 0
    print("Small folds, planted defects", checked, r)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    estimates(boards())
    print("CPU seconds", process_time()-start)
