"""Enumerate third-column weights for the outer eight-point GFN transform."""

from functools import cache
from itertools import combinations, product

import numpy as np

from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_tiles_fields import root


@cache
def multipliers(base):
    # W is in [0,q). For c > 0 need the shifts from 0 to c inclusive.
    choices = [(c, k) for c in range(1, base//2+1) for k in range(c+1)]
    return np.array(choices, dtype=np.int64).T


def intervals(value, base, q):
    """Disjoint inclusive W intervals for a + base*b + W*c = value modulo q."""
    radius = (base+1)*(base//2)
    value = min(value % q, -value % q)
    if value <= radius:
        return np.array([0]), np.array([q-1])
    c, k = multipliers(base)
    targets = k*q+np.array([value, -value])[:, None]
    left = ((targets-radius+c-1)//c).ravel()
    right = ((targets+radius)//c).ravel()
    use = (left < q) & (right >= 0)
    order = np.argsort(left[use])
    low = left[use][order]
    high = np.maximum.accumulate(right[use][order])
    breaks = np.flatnonzero(low[1:] > high[:-1]+1)+1
    return low[np.r_[0, breaks]], high[np.r_[breaks-1, -1]]


def intersect(first, second):
    """A common segment starts at the larger of its two lower endpoints."""
    left, right = first
    low, high = second
    start = np.union1d(left, low)
    i = np.searchsorted(left, start, side="right")-1
    j = np.searchsorted(low, start, side="right")-1
    valid = (i >= 0) & (j >= 0)
    start = start[valid]
    stop = np.minimum(right[i[valid]], high[j[valid]])
    keep = start <= stop
    return start[keep], stop[keep]


def weights(m, base, q):
    choices = intervals(m, base, q)
    for shift in range(1, 4):
        choices = intersect(choices, intervals(m*base**shift, base, q))
        if not len(choices[0]):
            break
    return choices


def contains(choices, weight):
    return bool(np.any((choices[0] <= weight) & (weight <= choices[1])))


def size(choices):
    return int((choices[1]-choices[0]+1).sum())


def controls():
    checked = 0
    for base, q in ((4, 73), (6, 211), (8, 401)):
        box = range(-base//2, base//2+1)
        exact = [set() for _ in range(q)]
        for weight in range(q):
            values = {(a+base*b+weight*c) % q for a, b, c in product(box, repeat=3)}
            for m in values:
                if all(m*base**j % q in values for j in range(1, 4)):
                    exact[m].add(weight)
        for m in range(q):
            lo, hi = weights(m, base, q)
            actual = {w for a, b in zip(lo, hi, strict=True) for w in range(a, b+1)}
            assert actual == exact[m]
            checked += q
    # Previously certified scaled DFT4 entries from gfn_discovery_tiles_width.md.
    q = 1_103_626_241
    for weight, a, b in ((623376817, 111181325, 738056771), (765522702, 223177992, 567711349)):
        assert contains(intersect(weights(a, 256, q), weights(b, 256, q)), weight)
    print("Direct reduced checks and physical weight pairs", checked, 2)


def inverse_parity():
    """The last two K levels use even powers and merge opposite arm types."""
    # At global depth two the first eight registers receive plain then
    # weighted in groups of four. The second eight reverse this order.
    parity = [((j//4) ^ (j//8)) % 2 for j in range(16)]
    for j in range(8):
        assert {parity[j], parity[j+8]} == {0, 1}


def census():
    # Include the ordinary inverse without a swapped join as a separate control.
    supports = ((0,), (4,), (2, 6), (1, 3, 5, 7), tuple(range(8)))
    inverse_parity()
    totals = [[] for _ in supports]
    compatible = []
    for q in PRIMES:
        rho = root(q, 16)
        rows = [weights(pow(rho, i, q), 256, q) for i in range(8)]
        pairs = [(i, j) for i, j in combinations(range(8), 2) if size(intersect(rows[i], rows[j]))]
        if pairs:
            compatible.append((q, pairs))
        for result, support in zip(totals, supports, strict=True):
            common = rows[support[0]]
            for j in support[1:]:
                if size(common) == 0:
                    break
                common = intersect(common, rows[j])
            result.append(size(common))
    print("Fields with a compatible pair, pair count", len(compatible), sum(len(p) for _, p in compatible))
    assert not compatible
    for support, counts in zip(supports, totals, strict=True):
        print("Support, mandatory counts, fields passing, min/max",
              support, counts[:6], sum(x > 0 for x in counts), min(counts), max(counts))
    assert [sum(x > 0 for x in counts) for counts in totals] == [64, 12, 0, 0, 0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable interval checks")
    controls()
    census()
