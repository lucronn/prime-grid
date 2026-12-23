"""Project the first two square corrections on both large Prime Grid tables."""
from itertools import product
from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly
import numpy as np

from grid_record_level7 import DEGREE
from grid_record_level7_order import levels
from grid_record_level7_predict import pixels
from grid_record_level7_sphere import ROWS, trace_power, transitions
from grid_record_normscan import E, R, remaining_labels
from grid_sphere_tree import tree

# In each integer, bit i is the coefficient of X^(4i). Check on the full
# state before trusting either polynomial at a production degree.
RELATIONS = {
    17: 0x3fcccc3c0ccf33ccc330fff0c33c33033000cc3c00,
    23: 0x2020002aa088a222880a8882a28282a288888220a2888a08808a082a08a0a808020808802280,
}
DEGREES = (E-2, DEGREE)
CHECKS = (5, 7, 11, 13, 19, 23, 25, 29, 35)
LOG = {pow(5, i, 32): i for i in range(8)}
EDGES, OUTPUT = transitions(8, LOG)
BYTE = np.arange(256, dtype=np.uint8)
TURN = np.array([(BYTE << i) | (BYTE >> (8-i)) for i in range(8)])


def colors(q):
    points = [(x, y, z) for x, y, z in product(range(q), repeat=3)
              if (4*x*x+3*y*y+z*z-8) % q == 0]
    loc = {point: i for i, point in enumerate(points)}
    half = (q+1)//2
    perm = []
    for sign in (-1, 1):
        branch = [loc[z*half % q, (sign*x-y*half) % q, (sign*x+3*y*half) % q]
                  for x, y, z in points]
        assert sorted(branch) == list(range(len(points)))
        perm.append(branch)
    return points, loc, np.array(perm)


def transfer(q, depths):
    base, i7, left = colors(7)
    extra, iq, right = colors(q)
    assert all(((z*z-8) % q == 0) == (x == y == 0) for x, y, z in extra)
    print(q, "sphere colors", len(extra))
    perm = left[:, :, None]*len(extra)+right[:, None, :]
    gather = np.argsort(perm.reshape(2, -1), axis=1)
    row = np.array([u[-1]*q+v[-1] for u in base for v in extra])
    state = np.zeros((4, len(row)), np.uint8)
    first = 2

    def color_at(point, mod):
        return tuple(a*pow(2, -first, mod) % mod for a in point)

    for point in tree(first):
        u, y, _ = point
        slope = u*pow(y, -1, 16) % 16
        color = i7[color_at(point, 7)]*len(extra)+iq[color_at(point, q)]
        state[slope//4, color] ^= 1 << LOG[y % 32]

    # Reduce the requested powers to short sums, then accumulate those sums
    # and the certificate simultaneously along a single orbit.
    mask = RELATIONS[q]
    modulus = nmod_poly([int(d) for d in bin(mask)[2:][::-1]], 2)**4
    targets = sorted(depths)
    maps = [pow(nmod_poly([0, 1], 2), m-first, modulus) for m in targets]
    maps.append(modulus)
    sums = np.zeros((len(maps), *state.shape), np.uint8)
    future = np.empty_like(state)
    for i in range(modulus.degree()+1):
        for j, coeffs in enumerate(maps):
            if coeffs[i]:
                sums[j] ^= state
        combined = state[:2] ^ TURN[4, state[2:]]
        for a, edge in enumerate(EDGES):
            for side, (dest, shift) in enumerate(edge):
                future[dest] = TURN[shift, combined[a, gather[side]]]
        state, future = future, state
    assert not sums[-1].any()

    result = {}
    for m, value in zip(targets, sums[:-1], strict=True):
        packed = np.zeros(7*q, np.uint8)
        for i, shift in enumerate(OUTPUT):
            np.bitwise_xor.at(packed, row, TURN[shift, value[i] ^ value[i+2]])
        bits = np.unpackbits(packed[:, None], axis=1, bitorder="little")
        result[m] = bits.reshape(7, q, 8)[:, :, [LOG[z] for z in range(1, 32, 4)]]
    return result


def exact(tables, degree, q):
    answer = np.zeros((7, q, 8), np.uint8)
    for lower, k in levels(degree):
        def lift(z, mod):
            trace = z*pow(2, lower//2, mod) % mod
            return trace_power(trace, lower, k, mod)*pow(2, -(degree//2), mod) % mod

        cols = [trace_power(a, lower, k, 32)//4 for a in range(1, 32, 4)]
        assert sorted(cols) == list(range(8))
        # Multiple auxiliary rows can map to one row. XOR each separately.
        for u in ROWS:
            for v in range(q):
                answer[lift(u, 7), lift(v, q), cols] ^= tables[lower//2][u, v]
    return answer


def direct(degree, tables):
    """Factor the small labels, identifying lower orders by smaller occurrences."""
    lower = set()
    answer = {q: np.zeros((7, q, 8), np.uint8) for q in tables}
    hits = []
    for d in range(1, degree+1, 2):
        if degree % d:
            continue
        size = 1 << (d+2)
        for a in range(1, isqrt(size)+1, 2):
            if a % 3 == 0:
                continue
            z = a if a % 4 == 1 else -a
            n = size-z*z
            if n % 7 == 0:
                continue
            odd = [(int(p), int(v)) for p, v in fmpz(n).factor() if v % 2]
            if len(odd) != 1:
                continue
            (p, v), = odd
            if d < degree:
                lower.add(p)
            elif v % 4 == 1 and p not in lower:
                s = isqrt(n//p)
                assert n == p*s*s
                hits.append(s)
                for q in tables:
                    assert (s % q == 0) == (n % q == 0)
                    pos = (z*pow(4, d//2, 7) % 7, z*pow(2, -(d//2), q) % q, z//4 % 8)
                    answer[q][pos] ^= 1
    for q in tables:
        assert np.array_equal(answer[q], exact(tables[q], degree, q))
    counts = [sum(s % q == 0 for s in hits) for q in (17, 23, 17*23)]
    return [len(hits), sum(s > 1 for s in hits), *counts]


def grid_example():
    n = (1 << 31) - 42_401**2
    assert n == 349_638_847 == 2287*(17*23)**2
    assert pixels([17, 23, 2287, n]) == {17: 1, 23: 1, 2287: 1, n: 0}


def report(tables, degree):
    raw = None
    composite = np.zeros((5, 8), np.int64)
    for q, values in tables.items():
        table = exact(values, degree, q)[ROWS]
        poles = [z for z in range(q) if (z*z-8) % q == 0]
        before = np.bitwise_xor.reduce(table, axis=1)
        assert raw is None or np.array_equal(before, raw)
        raw = before
        composite = np.maximum(composite, table[:, poles].sum(axis=1, dtype=np.int64))
        change = np.bitwise_xor.reduce(table[:, poles], axis=1)
        after = before ^ change
        print(degree, q, "odd pole entries", int(table[:, poles].sum()),
              "before, changed, after", int(before.sum()), int(change.sum()), int(after.sum()),
              "column 1", before[:, 0].tolist(), change[:, 0].tolist(), after[:, 0].tolist())
    print("Composite lower bound", degree, composite.sum())
    return int(composite.sum())


def live_groups():
    for modulus in (7*17, 7*23, 7*17*23):
        rows = []
        for _, labels in remaining_labels():
            rows.append(np.bincount(labels % modulus, minlength=modulus))
        occupancy = np.array(rows)
        totals = occupancy.sum(axis=0)
        valid = np.ones(modulus, bool)
        for p in (7, 17, 23):
            if modulus % p == 0:
                z = 1 + np.arange(modulus)*pow(2, R, p)
                valid &= (z*z-pow(2, E, p)) % p != 0
        assert np.array_equal(occupancy > 0, np.broadcast_to(valid, occupancy.shape))
        assert totals.sum() == 13_075_787
        print('Live', modulus, valid.sum(), totals[valid].min(), totals[valid].max(),
              occupancy[:, valid].min(), occupancy[:, valid].max())


def main():
    ctx.threads = 1
    start = process_time()
    depths = {d//2 for degree in (*DEGREES, *CHECKS) for d, _ in levels(degree)}
    tables = {q: transfer(q, depths) for q in RELATIONS}
    print('Transfers CPU seconds', round(process_time()-start, 3))
    counts = np.sum([direct(d, tables) for d in CHECKS], axis=0)
    print("Small checks", counts.tolist())
    assert counts.tolist() == [23_066, 611, 238, 117, 2]
    grid_example()
    bounds = [report(tables, d) for d in DEGREES]
    assert bounds == [58, 61]
    live_groups()
    print('Total CPU seconds', round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    main()
