"""Replay the public rectangles from five-field signatures and compare all orientations."""

from hashlib import sha256
from math import gcd
from itertools import product

from flint import ctx
from gmpy2 import is_prime
import numpy as np

from gfn_discovery_field_forecast import SCREEN42, advance, digest
from gfn_discovery_field_reverse import rebuild
from gfn_discovery_parity_grid import N, SIZE, axis, select
from prime_thirteen_balanced import upper_tail
from prime_thirteen_balanced_check import choose
from prime_thirteen_survival_check import OFFSETS


def verify_tail():
    """Enumerate all choices for small examples with zero, one and two hit changes."""
    for outcomes in ([(1, 1)]*3, [(1, 0), (2, 1), (0, 2), (0, 2), (1, 1)]):
        totals = [sum(values) for values in product(*outcomes)]
        for hits in range(2*len(outcomes)+2):
            tail = upper_tail(np.asarray(outcomes), hits)
            assert tail*len(totals) == sum(value >= hits for value in totals)


def pairs(columns, rows, start):
    bits = np.array([sum(1 << x for x in group) for _, group in columns], dtype=np.uint64)
    eligible = [i for i, row in enumerate(rows) if gcd(row.d//2, 30_030) == 1]
    i, j = np.nonzero(start[eligible])
    i = np.asarray(eligible)[i]
    row_bits = np.array([sum(1 << x for x in r.pair) for r in rows], dtype=np.uint64)
    sig = row_bits[i] | bits[j]
    assert np.all(np.bitwise_count(sig) == 5)
    d = np.asarray([row.d for row in rows])[i]
    cell = i*SIZE+j
    order = np.lexsort((d, sig))
    # Ascending bit signatures give colex order on sets of the same size.
    sorted_sig = sig[order]
    lo = np.r_[0, np.flatnonzero(np.diff(sorted_sig))+1]
    lo = lo[np.diff(np.r_[lo, len(sig)]) >= 2]
    first, second = order[lo], order[lo+1]
    assert np.all(d[first] < d[second])
    index = np.lexsort((sig[first], d[second], d[first]))
    previous = None
    rectangles = []
    for k in index:
        key = d[first[k]], d[second[k]]
        pair = int(cell[first[k]]), int(cell[second[k]])
        if previous == key:
            rectangles.append((pending, pair))
            previous = None
        else:
            pending = pair
            previous = key
    rng = np.random.default_rng(202612235000)
    sample = sorted(rng.permutation(len(rectangles))[:8192])
    return np.array([rectangles[k] for k in sample], dtype="<u4").reshape(-1, 2)


def main():
    ctx.threads = 1
    verify_tail()
    columns = axis()
    rows = select(columns)
    cuts = rebuild(columns, rows)
    cuts[42], _ = advance(columns, rows, cuts[41], 41)
    assert digest(cuts[42]) == SCREEN42
    sample = pairs(columns, rows, cuts[32])
    masks = []
    for index in sample.ravel().tolist():
        i, j = divmod(index, SIZE)
        center = rows[i].key*columns[j][0]//2
        # GMP gives an independent probable-prime comparison to FLINT's proved decisions.
        masks.append(sum(1 << k for k, delta in enumerate(OFFSETS) if is_prime(center+delta, 25)))
    mask = np.asarray(masks, dtype="<u2").reshape(sample.shape)
    rng = np.random.default_rng(202612233000+N)
    random = rng.integers(0, 2, size=len(sample)//2, dtype=np.uint8)
    dense = choose(np.bitwise_count(mask), random)
    direct = choose(cuts[40].flat[sample].astype(np.uint8), random)
    passed = cuts[42].flat[sample].astype(np.uint8)
    for name, data in (("cells", sample), ("masks", mask), ("dense", dense), ("passes", passed)):
        print(name, sha256(data.tobytes()).hexdigest())
    for orientations in (random, dense, direct):
        chosen = np.column_stack((orientations, 1-orientations)).ravel()
        print("Chosen and passed", len(chosen), passed[np.arange(len(chosen)), chosen].sum())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable public inventory checks")
    main()
