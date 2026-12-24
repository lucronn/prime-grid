"""Affine rank certificates for arbitrary retained subsets of the fourth-power grid."""

from argparse import ArgumentParser
from itertools import combinations
from math import prod
from pathlib import Path

import numpy as np
from flint import fmpz, fmpz_mat

from gfn_family_four_prune import FLOOR, REFERENCE, addresses, choose, even, load

UNIT = 2520  # Common denominator for all address multiplicities through nine.
SCALE = UNIT * 10**6


def verify_lattice(left, right, live, retained, primes):
    """Check actual surviving edges in one trimmed row and their integer span."""
    x = min(left)
    assert x == 805000
    products = np.fromiter(right, dtype="<u8") * x
    ranks = live.searchsorted(products).clip(max=len(live)-1)
    valid = live[ranks] == products
    assert valid.sum() == 1693 and retained[ranks[valid]].all()
    rows = []
    for z in products[valid][:300]:
        fs = right[int(z)//x]
        assert prod(fs)*x == int(z)
        rows.append([1]+[fs.count(p) for p in primes])
    normal = fmpz_mat(rows).hnf()
    assert all(normal[i, j] == int(i == j) for i in range(300) for j in range(83))
    print("Lattice, left, live partners, rows, rank", x, valid.sum(), len(rows), 83)


def vertices(axes, primes):
    """One intercept per side and one common coordinate per prime."""
    assert len(set(primes)) == len(primes) and all(fmpz(p).is_prime() for p in primes)
    rows = []
    for side, axis in enumerate(axes):
        for key, fs in axis.items():
            assert prod(fs) == key and set(fs).issubset(primes)
            rows.append([1-side, side]+[fs.count(p) for p in primes])
    return np.array(rows, dtype=np.int64)


def degrees(axes, live, retained):
    """Divide one unit among all grid addresses of each distinct admitted product."""
    x, y = (np.array(list(axis), dtype="<u8") for axis in axes)
    assert len(x) == len(y) and int(x.max())*int(y.max()) < 2**64
    table = addresses(x, y, live)
    count = np.bincount(table.ravel(), minlength=len(live)+1)
    assert np.array_equal(count[:-1] > 0, retained)
    count[-1] = 0
    present = count > 0
    assert count.max() <= 9 and np.all(UNIT % count[present] == 0)
    share = np.zeros(len(count), dtype=np.uint16)
    share[present] = UNIT//count[present]
    weights = share[table]
    for start in range(0, len(x), 64):
        rows = slice(start, start+64)
        found = table[rows] < len(live)
        assert np.array_equal(np.multiply.outer(x[rows], y)[found], live[table[rows][found]])
    degree = np.concatenate([weights.sum(axis=j, dtype=np.int64) for j in (1, 0)])
    assert degree.min() > 0 and degree.sum() == 2*UNIT*retained.sum()
    return degree


def leverage(rows, degree, rounds):
    """Exact rational leverage rounded up once after integer weight updates."""
    count, dim = rows.shape
    assert rows.min() >= 0
    indices = [np.repeat(np.arange(dim), row).tolist() for row in rows]
    weight = np.full(count, 1 << 24, dtype=np.int64)
    eye = fmpz_mat(np.eye(dim, dtype=np.int64).tolist())
    total = int(degree.sum())
    for step in range(rounds+1):
        assert count*int(weight.max())*int(rows.max())**2 < 2**63
        gram = fmpz_mat((rows.T @ (weight[:, None]*rows)).tolist())
        numer, denom = gram.inv().numer_denom()
        assert denom > 0 and gram*numer == eye*denom
        d = int(denom)
        inverse = [[int(value) for value in row] for row in numer.tolist()]
        diagonal = [sum(inverse[i][j] for i in ids for j in ids) for ids in indices]
        assert min(diagonal) > 0
        if step == rounds:
            scores = [int(w)*v for w, v in zip(weight, diagonal, strict=True)]
            assert sum(scores) == dim*d
            return np.array([(s*SCALE+d-1)//d for s in scores], dtype=np.int64)
        # Target a leverage score proportional to each vertex's incident weight.
        weight = np.array([(dim*int(g)*d+total*v-1)//(total*v)
                           for g, v in zip(degree, diagonal, strict=True)], dtype=np.int64)


def outside_limit(degree, budget):
    """Exclude medium cuts using the two complete rectangles and their capacities."""
    width = len(degree)//2
    mass = degree.sum()//2
    size = np.arange(width+1, dtype=np.int64)
    pairs = size**2//4
    incident = np.r_[0, np.cumsum(np.sort(degree)[:width])]
    loss = np.maximum(incident-2*UNIT*pairs, mass-UNIT*(width**2-width*size+2*pairs))
    limit = int(np.flatnonzero(loss <= budget)[-1])
    assert 2*limit <= width
    return limit


def rank_bound(rows, degree, floor, rounds):
    """Bound the total whitened row mass outside the largest kept component."""
    assert len(rows) == len(degree) and len(rows) <= 5350
    width = len(rows)//2
    budget = int(degree.sum()//2)-UNIT*floor
    limit = outside_limit(degree, budget)
    scores = leverage(rows, degree, rounds)
    left, right = np.tril_indices(limit+1)
    # Represent every pair with a+b <= limit once.
    a, b = left-right, right
    allowed = budget+2*UNIT*a*b
    required = (np.r_[0, np.cumsum(np.sort(degree[:width]))][a]
                +np.r_[0, np.cumsum(np.sort(degree[width:]))][b])
    valid = required <= allowed
    a, b, allowed = a[valid], b[valid], allowed[valid]
    best = np.full(len(a), scores.sum(), dtype=np.int64)
    for price in range(41):
        residual = scores-price*degree
        x = np.r_[0, np.cumsum(np.sort(residual[:width])[::-1])]
        y = np.r_[0, np.cumsum(np.sort(residual[width:])[::-1])]
        best = np.minimum(best, price*allowed+x[a]+y[b])
    j = int(best.argmax())
    rank = rows.shape[1]-2-int(best[j]//SCALE)
    print("Outside limit, pairs, worst split, scaled bound, rank",
          limit, len(a), int(a[j]), int(b[j]), int(best[j]), rank)
    return rank


def witness_check(live, primes, omit):
    """Reconstruct a spanning sample by direct division, independently of grid addresses."""
    rows = []
    for z in live[::4096]:
        value = int(z)
        row = [1]
        for p in primes:
            exponent = 0
            while value % p == 0:
                value //= p
                exponent += 1
            if p in omit and exponent:
                break
            if p not in omit:
                row.append(exponent)
        else:
            assert value == 1
            rows.append(row)
    rank = fmpz_mat(rows).rank()-1
    assert len(rows) == 899 and rank == 75
    print("Direct witness sample size and affine rank", len(rows), rank)


def small_check():
    """Compare the bound with all admissible subsets, including a duplicated product."""
    axes = ({2: [2], 3: [3], 4: [2, 2], 5: [5]},
            {3: [3], 5: [5], 7: [7], 11: [11]})
    primes = [2, 3, 5, 7, 11]
    rows = vertices(axes, primes)
    products = {}
    for i, x in enumerate(axes[0]):
        for j, y in enumerate(axes[1]):
            value = [1]+(rows[i, 2:]+rows[4+j, 2:]).tolist()
            assert products.setdefault(x*y, value) == value
    live = np.array(sorted(products), dtype="<u8")
    degree = degrees(axes, live, np.ones(len(live), dtype=bool))
    bound = rank_bound(rows, degree, 11, 0)
    ranks = [fmpz_mat(list(keep)).rank()-1 for count in range(11, len(live)+1)
             for keep in combinations(products.values(), count)]
    assert len(ranks) == 1941 and min(ranks) == bound == 4
    print("Small subsets and minimum rank", len(ranks), min(ranks))


def main(path):
    small_check()
    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == 4_093_353 and np.all(live[1:] > live[:-1]) and FLOOR == 3_640_000
    original = even.axes()
    primes = sorted({p for axis in original for fs in axis.values() for p in fs})
    assert len(primes) == 82
    degree = degrees(original, live, np.ones(len(live), dtype=bool))
    bound = rank_bound(vertices(original, primes), degree, FLOOR, 10)
    omit = (379, 397, 401, 409, 419, 421, 431)
    mask = np.ones(len(live), dtype=bool)
    for p in omit:
        mask &= live % p != 0
    assert set(omit).issubset(primes) and mask.sum() == 3_685_369
    assert bound == len(primes)-len(omit) == 75
    print("Full witness count and dimension", mask.sum(), bound)
    witness_check(live, primes, omit)

    left, right, retained = choose(live)
    assert retained.sum() == 3_672_287
    verify_lattice(left, right, live, retained, primes)
    trimmed = left, right
    degree = degrees(trimmed, live, retained)
    assert rank_bound(vertices(trimmed, primes), degree, FLOOR, 3) == 82


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable all rank checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    main(parser.parse_args().live)
