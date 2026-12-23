"""Paired census of original and previously unseen replacement bases."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import defaultdict
from math import comb

from flint import fmpz
import numpy as np

import gfn_discovery_parity_grid as grid
from gfn_discovery_field_forecast import SCREEN42
from gfn_discovery_parity_inventory import MASKS, STEP, direct, raw_hits
from gfn_discovery_parity_siblings import REVERSE_MASK, digest


REPLACEMENTS = (
    442, 446, 452, 448, 454, 458, 460, 464, 466, 470, 476, 472, 478, 482, 494,
    518, 520, 524, 496, 526, 506, 508, 512, 514, 542, 550, 554, 532, 530, 556,
    536, 538, 544, 572, 580, 578, 584, 548, 560, 586, 562, 568, 566, 574, 604,
    602, 610, 608, 614, 590, 592, 596, 620, 622, 626, 628, 632, 634, 638, 640, 644,
)
OLD = {32: grid.SCREENED, 40: MASKS[40], 41: REVERSE_MASK, 42: SCREEN42}
FRESH = "e7b5a26536eaf80f8330f859a77aed958d4582d020169419f9325d4650616ea2"
OVERLAP = "dace2711a2dbe1f907f8473e693c361afe2cefe62a526fdc11102ee0ab83d350"
SIZE = grid.SIZE


def geometry(columns, rows):
    replacements = dict(zip(sorted({r.d for r in rows}), REPLACEMENTS, strict=True))
    assert len(set(REPLACEMENTS)) == 61 and all(e % 2 == 0 and e % 3 for e in REPLACEMENTS)
    blocked = [0]*len(grid.VARIABLE)
    for j, (_, triple) in enumerate(columns):
        for i in triple:
            blocked[i] |= 1 << j
    ascending = [y for y, _ in reversed(columns)]
    amended = []
    disjoint = []
    for row in rows:
        a, b = row.pair
        e = replacements[row.d]
        x = e*(row.key//row.d)
        lower = -(-grid.LOW//x)
        upper = min(grid.HIGH, grid.T//(grid.RATIO*e))//x
        first = SIZE-bisect_right(ascending, upper)
        stop = SIZE-bisect_left(ascending, lower)
        available = ((1 << SIZE)-1) & ~(blocked[a] | blocked[b])
        disjoint.append(available)
        mask = ((1 << stop)-(1 << first)) & available
        amended.append(grid.Row(row.pair, e, x, mask, 0))
    old = grid.unpack(r.unique for r in rows)
    raw = grid.unpack(r.raw for r in amended)
    ranks = np.zeros(old.shape, dtype=np.int32)
    for i, active, subset in grid.family_ranks(columns, rows, grid.unpack(disjoint)):
        ranks[i, active] = subset

    seen = np.zeros(comb(len(grid.VARIABLE), 5), dtype=np.uint16)
    source = np.zeros_like(seen)
    owner = np.empty(len(seen), dtype=np.int32)
    prior_cells = np.empty(old.shape, dtype=np.int32)
    fresh = np.zeros_like(old)
    overlap = np.zeros_like(old)
    by_old, by_new = defaultdict(list), defaultdict(list)
    for i, (a, b) in enumerate(zip(rows, amended, strict=True)):
        by_old[a.d].append(i)
        by_new[b.d].append(i)
    for e in sorted(set(by_old) | set(by_new)):
        for i in by_old[e]:
            source[ranks[i, old[i]]] = e
            owner[ranks[i, old[i]]] = i*SIZE+np.flatnonzero(old[i])
        for i in by_new[e]:
            col = np.flatnonzero(raw[i])
            subset = ranks[i, col]
            first = seen[subset] != e
            before = source[subset] == e
            fresh[i, col] = first & ~before
            overlap[i, col] = first & before
            prior_cells[i, overlap[i]] = owner[subset[first & before]]
            seen[subset] = e
    assert (old.sum(), fresh.sum(), overlap.sum()) == (5_801_814, 2_478_899, 2_257_323)
    assert (digest(old), digest(fresh), digest(overlap)) == (grid.GEOMETRY, FRESH, OVERLAP)
    print("Fresh and overlap masks", digest(fresh), digest(overlap))
    print("Fresh rows and columns", np.any(fresh, axis=1).sum(), np.any(fresh, axis=0).sum())
    print("Old, fresh, overlap", old.sum(), fresh.sum(), overlap.sum())
    return amended, ranks, old, fresh, overlap, prior_cells[overlap]


def shallow(columns, rows, q):
    """Direct join allowing zero keys. Independently check every hit at full base."""
    x = [r.key % q for r in rows]
    y = [value % q for value, _ in columns]
    index = defaultdict(list)
    for j, value in enumerate(y):
        if value:
            index[pow(value, grid.N, q)].append(j)
    matches = [i*SIZE+j for i, v in enumerate(x) if v
               for j in index.get(-pow(v, -grid.N, q) % q, ())]
    cells = np.array(matches, dtype=np.uint32)
    bases = np.array(x, dtype=np.uint64)[cells//SIZE]*np.array(y, dtype=np.uint64)[cells % SIZE] % q
    for _ in range(21):
        bases = bases*bases % q
    assert np.all(bases == q-1)
    return cells


def records(columns, rows, primes, bits):
    if bits == 32:
        for q in primes:
            yield shallow(columns, rows, q)
        return
    stream = raw_hits(columns, rows, primes, band41=bits == 41, band42=bits == 42)
    offset = 0
    samples = {0, len(primes)//2, len(primes)-1}
    for j, q in enumerate(primes):
        end = offset+1+int(stream[offset])
        hits = stream[offset+1:end]
        if len(hits):
            assert hits[-1] < SIZE**2 and np.all(hits[:-1] < hits[1:])
        if j in samples:
            assert hits.tolist() == direct(columns, rows, q)
        offset = end
        yield hits
    assert offset == len(stream)


def census(columns, rows, amended, ranks, old, fresh, overlap, owners):
    primes = grid.progression_primes(STEP, 1 << 42)
    assert primes == [q for q in range(1+STEP, 1 << 42, STEP) if fmpz(q).is_prime()]
    original = old.ravel()
    offered = fresh.ravel()
    family = ranks.ravel()
    live_old = original.copy()
    live_new = offered.copy()
    live_common = overlap.ravel().copy()
    free = offered.copy()
    related = offered.copy()
    lower = 0
    for bits in (32, 40, 41, 42):
        band = [q for q in primes if lower < q < 1 << bits]
        prior = records(columns, rows, band, bits)
        later = records(columns, amended, band, bits)
        before = live_new.copy()
        transferred = before.copy()
        exact = before.copy()
        queried = hits = reused = joint = 0
        for q, first, second in zip(band, prior, later, strict=True):
            a = first[original[first]]
            b = second[offered[second]]
            live_old[a] = False
            live_new[b] = False
            live_common[second] = False
            hits += len(b)
            if not len(a):
                continue
            queried += 1
            if not len(b):
                continue
            free[b] = False
            transferred[b] = False
            reused += len(b)
            if len(a)*len(b) < 512:
                sources = set(family[a].tolist())
                common = [c for c in b.tolist() if family[c] in sources]
            else:
                common = b[np.isin(family[b], family[a], kind="sort")].tolist()
            if common:
                by_set = defaultdict(set)
                for cell in a.tolist():
                    by_set[family[cell]].add(rows[cell//SIZE].d)
                for cell in common:
                    e = amended[cell//SIZE].d
                    assert e not in by_set[family[cell]]
                    assert all(pow(e, grid.N, q) == pow(d, grid.N, q)
                               for d in by_set[family[cell]])
                exact[common] = False
                related[common] = False
                joint += len(common)
        assert not np.any(live_new & ~free) and not np.any(free & ~related)
        assert digest(live_old.reshape(old.shape)) == OLD[bits]
        assert np.array_equal(live_common[overlap.ravel()], live_old[owners])
        print("Bits, q, queried, fresh strikes, reused strikes, same set",
              bits, len(band), queried, hits, reused, joint)
        print("Removals off same starting list, direct / reuse / same set",
              *(before.sum()-x.sum() for x in (live_new, transferred, exact)))
        print("Original, overlap, fresh, reuse, same set survivors",
              *(x.sum() for x in (live_old, live_common, live_new, free, related)))
        print("Fresh SHA256", digest(live_new.reshape(fresh.shape)))
        lower = 1 << bits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable selection and arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--census", action="store_true")
    args = cli.parse_args()
    axis = grid.axis()
    selected = grid.select(axis)
    data = geometry(axis, selected)
    if args.census:
        census(axis, selected, *data)
