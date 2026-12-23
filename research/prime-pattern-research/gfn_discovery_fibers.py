"""Exact admissible geometry for nonlinear reassignments of the parity grid."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from itertools import accumulate, combinations
from math import comb, isqrt, prod

import numpy as np

import gfn_discovery_parity_grid as grid


SIZE = grid.SIZE
QUOTA = 1_591_069


def degree_checks(rows, columns):
    x = sorted(row.key for row in rows)
    y = sorted(value for value, _ in columns)
    pairs = [row.key//row.d for row in rows]
    lo = -(-grid.LOW//(max(pairs)*max(y)))
    hi = grid.HIGH//(min(pairs)*min(y))
    assert (lo, hi) == (437, 892) and hi-lo < 512
    assert len(set(x)) == len(set(y)) == SIZE
    assert all(p % (1 << 19) == 1 and p > 1 << 29 for p in grid.VARIABLE)
    assert all(row.key % (1 << 19) == row.d for row in rows)
    assert all(v % (1 << 19) == 1 for v in y)
    guarded = min(hi, isqrt(grid.T//(grid.RATIO*min(pairs)*min(y))))
    assert guarded == 652
    for modulus, bound in ((512, hi), (256, guarded)):
        limit = (1 << 20)//modulus
        assert all((k & -k)*modulus <= 1 << 19 for k in range(1, limit))
        assert comb(1 << 19, limit) % modulus == modulus//2
        assert modulus//2 <= bound-lo < modulus
        print("Range, modulus, first failed translation", lo, bound, modulus, limit)

    g1, g2, g10 = (min(b-a for a, b in zip(x, x[h:])) for h in (1, 2, 10))
    width = grid.HIGH//min(y)
    max_repeat = max(Counter(pairs).values())
    assert max(x) < 1 << 70 and width < 1 << 70
    assert g1 > 1 << 31 and g2 > 1 << 47
    assert g1**3 > 4*width and g2**2 > 2*width
    assert width+(width//g10)*max(x) < min(grid.VARIABLE)**3
    assert 10 < max_repeat == 30 and len(set(pairs)) == 703
    assert 2*min(x)*min(y) > grid.HIGH
    print("X gaps, A maximum, maximum rows per prime pair", g1, g2, g10, width, max_repeat)

    incidences = Counter(i for _, triple in columns for i in triple)
    shared = Counter(pair for _, triple in columns for pair in combinations(triple, 2))
    caps = sorted((SIZE-incidences[a]-incidences[b]+shared[a, b]
                   for a, b in (row.pair for row in rows)), reverse=True)
    assert min(caps) == 2022
    prefix = list(accumulate(caps, initial=0))

    def capacity(dx, dy):
        assert dy <= caps[-1]
        return prefix[dx]+(SIZE-dx)*max(1, dy)

    def total(d):
        # For k=1 the intercept can have degree d, unlike the top coefficient.
        return max((capacity(d if k == 1 else d-k, k), k) for k in range(1, d+1))

    def box(d):
        return max(capacity(d, k) for k in range(d+1))

    assert total(594)[0] < QUOTA <= total(595)[0]
    k = next(i for i in range(1, 400) if box(i) >= QUOTA)
    assert k > 316
    print("Disjoint, total limits, last box, caps", prefix[-1], total(594),
          total(595), k-1, box(k-1), box(k))
    print("Nonidentity caps by bidegree",
          [(i, max(max_repeat*SIZE, box(i))) for i in (2, 4, 8, 16, 32, 64, 128, 316)])
    for percent in (100, 99, 95, 90, 50, 10):
        quota = -(-QUOTA*percent//100)
        assert max_repeat*SIZE < quota
        last_total = next(i for i in range(1, 596) if total(i)[0] >= quota)-1
        last_box = next(i for i in range(1, 318) if box(i) >= quota)-1
        assert (last_total-1)*SIZE < quota
        print("Percent, needed, last total, last box", percent, quota, last_total, last_box)
    return lo, guarded


def assignment(weights):
    """Maximum rectangular injection. Verify optimality with the dual potentials."""
    n, m = len(weights), len(weights[0])
    assert m >= n
    u = [0]*(n+1)
    v = [0]*(m+1)
    match = [0]*(m+1)
    path = [0]*(m+1)
    # Hungarian shortest augmentations for the negated rewards.
    for i in range(1, n+1):
        match[0] = i
        slack = [10**12]*(m+1)
        used = [False]*(m+1)
        col = 0
        while match[col]:
            used[col] = True
            row = match[col]
            for j in range(1, m+1):
                if used[j]:
                    continue
                reduced = -weights[row-1][j-1]-u[row]-v[j]
                if reduced < slack[j]:
                    slack[j] = reduced
                    path[j] = col
            step, target = min((slack[j], j) for j in range(1, m+1) if not used[j])
            for j in range(m+1):
                if used[j]:
                    u[match[j]] += step
                    v[j] -= step
                else:
                    slack[j] -= step
            col = target
        while col:
            match[col] = match[path[col]]
            col = path[col]
    chosen = [-1]*n
    for j, i in enumerate(match[1:]):
        if i:
            chosen[i-1] = j
    assert len(set(chosen)) == n and min(chosen) >= 0
    score = sum(weights[i][j] for i, j in enumerate(chosen))
    assert all(x <= 0 for x in v[1:])
    assert all(-u[i+1]-v[j+1] >= value
               for i, row in enumerate(weights) for j, value in enumerate(row))
    assert score == -sum(u[1:])-sum(v[1:])
    return chosen, score, [-x for x in u[1:]], [-x for x in v[1:]]


def encode(mask):
    return int.from_bytes(np.packbits(mask, bitorder="little"), "little")


def collision_bound(carriers, masks, payoffs, source_price, setting_price):
    """Account for any number of groups choosing the same multiplier."""
    assert min(source_price) >= 0
    checks = deficits = 0
    upper = sum(source_price)
    for j, mask in enumerate(masks):
        # Charge the first set in full. Every later set loses its intersection
        # with the first one, even when those intersections overlap each other.
        demand = [(row[j]-price, source & mask)
                  for row, price, source in zip(payoffs, source_price, carriers, strict=True)
                  if row[j] > price]
        demand.sort(reverse=True)
        most = 0
        for i, (cost, first) in enumerate(demand):
            for other, tail in demand[i+1:]:
                overlap = (first & tail).bit_count()
                cost += max(0, other-overlap)
                checks += 1
                deficits += overlap < other
            most = max(most, cost)
        assert most >= setting_price[j]
        upper += most
    print("Intersection pairs, positive residuals, union ceiling", checks, deficits, upper)
    return upper


def remap(rows, columns, lo, hi):
    old = sorted({row.d for row in rows})
    new = [e for e in range(lo, hi+1) if e % 2 == 0 and e % 3]
    assert len(old) == 61 and set(old) <= set(new)
    pairs = defaultdict(int)
    for row in rows:
        pairs[row.pair] |= 1 << old.index(row.d)
    # A set of five primes can have several pair/triple presentations.
    # Collect every available source multiplier at its combinatorial rank.
    size = comb(len(grid.VARIABLE), 5)
    groups = np.zeros(size, dtype=np.uint64)
    first = np.zeros(size, dtype=np.uint8)
    stop = np.zeros(size, dtype=np.uint8)
    products = [v for v, _ in reversed(columns)]
    triples = np.array([t for _, t in reversed(columns)], dtype=np.int32)
    lookup = np.array([[comb(i, k) for i in range(len(grid.VARIABLE))]
                       for k in range(1, 6)], dtype=np.int32)
    assert len(new) < 256
    for pair, signature in pairs.items():
        pair_value = prod(grid.VARIABLE[i] for i in pair)
        live = np.flatnonzero(~np.isin(triples, pair).any(axis=1))
        fields = np.empty((5, len(live)), dtype=np.int32)
        fields[:3] = triples[live].T
        fields[3:] = np.asarray(pair)[:, None]
        fields.sort(axis=0)
        rank = lookup[np.arange(5)[:, None], fields].sum(axis=0)
        # For a fixed e the allowed triple products form one interval.
        # Both interval endpoints decrease with e. Invert the two staircases.
        start, end = [], []
        for e in reversed(new):
            key = pair_value*e
            bound = min(grid.HIGH, grid.T//(grid.RATIO*e))
            start.append(bisect_left(products, -(-grid.LOW//key)))
            end.append(bisect_right(products, bound//key))
        left = len(new)-np.searchsorted(start, live, "right")
        right = len(new)-np.searchsorted(end, live, "right")
        prior = groups[rank] != 0
        assert np.all(first[rank[prior]] == left[prior])
        assert np.all(stop[rank[prior]] == right[prior])
        groups[rank] |= np.uint64(signature)
        first[rank], stop[rank] = left, right

    active = groups != 0
    keys, first, stop = groups[active], first[active], stop[active]
    carriers = {d: encode((keys & np.uint64(1 << i)) != 0) for i, d in enumerate(old)}
    raw = [encode((first <= j) & (j < stop)) for j in range(len(new))]
    unseen = [mask & ~carriers.get(e, 0) for e, mask in zip(new, raw, strict=True)]
    all_values = sum(mask.bit_count() for mask in raw)
    extra = sum(mask.bit_count() for mask in unseen)
    assert all_values-extra == sum(row.unique.bit_count() for row in rows) == 5_801_814
    print("Source five-sets, tested replacement settings, total, new",
          len(keys), len(new), all_values, extra)

    for label, masks in (("total", raw), ("additional", unseen)):
        weights = [[(source & mask).bit_count() for mask in masks]
                   for source in carriers.values()]
        choices, score, source_price, setting_price = assignment(weights)
        upper = sum(max(row) for row in weights)
        assert score <= upper
        print(label, "injective optimum, relaxed ceiling", score, upper)
        if label == "total":
            bound = collision_bound(carriers.values(), masks, weights, source_price, setting_price)
            assert score == bound == 5_801_814
        if label == "additional":
            assert score == 2_478_899 and upper == 2_761_267
            print("New e in increasing d order", ",".join(str(new[j]) for j in choices))
            whole = sum((source & raw[j]).bit_count()
                        for source, j in zip(carriers.values(), choices, strict=True))
            print("All outputs, overlap, fraction needed", whole, whole-score, QUOTA/score)
            print("42-bit proportional illustration", score*3_603_715/5_801_814)
            print("New with settings outside old range",
                  sum(weights[i][j] for i, j in enumerate(choices) if new[j] not in old))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable geometry and assignment checks")
    axis = grid.axis()
    input_rows = grid.select(axis)
    remap(input_rows, axis, *degree_checks(input_rows, axis))
