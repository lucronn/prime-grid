"""Check the alternating inverse powers and mirrored root orders in all 64 fields."""
from collections import Counter

import numpy as np

from gfn_family_gauge import K, LIMIT, PRIMES, R, errors, next_peak, pair_sum, scaled
from gfn_family_gauge_repair import finish_bounds, incoming16, permutation


GROUPS = np.arange(1 << 14)
CHILDREN = np.arange(1 << 15)
PERMUTATIONS = {a: permutation(a) for a in (-4, -2, -1, 1, 2, 4)}


def terminal_caps(q, err):
    """The same terminal weight determines the wrap error and the final floor product."""
    h = q // 2
    residual = err[1 << 17:]
    wrapped = (q * LIMIT + h * residual) // R
    assert wrapped.min() >= h
    # Row i has (i+1) plain products and (7-i) wrapped ones, counting multiplicity.
    # The maximum occurs at row zero. Check the largest value in unbounded integers.
    assert 2 * h * (h + 7 * int(wrapped.max())) + LIMIT * q < 1 << 63
    raw = (2 * h * (h + 7 * wrapped) + LIMIT * q) // R
    high = q + pair_sum(scaled(raw, residual))
    return np.maximum(high, q + 2 * abs(q - K))


def choices(q, err, cap, m):
    """Return d14 entry bounds indexed by ancestor exchange, d14 exchange and group."""
    row = err[1 << 15:1 << 16]
    weights = err[1 << 16:1 << 17]
    step = 1 << (m - 1)
    vv = [q + pair_sum(scaled(cap, weights[PERMUTATIONS[a]])) for a in (-step, step)]
    uu = np.full_like(vv[0], q + 2 * abs(q - K))
    assert max(uu.max(), vv[0].max(), vv[1].max()) < LIMIT
    result = np.empty((2, 2, len(GROUPS)), dtype=np.int64)
    for exchange in (0, 1):
        odd = (CHILDREN & 1) != exchange
        usual = np.where(odd, row, row[::-1])
        even_peak = next_peak(q, uu, usual)
        if m == 1:
            # Here the flipped d15 output belongs to VV, while UU stays ordinary.
            high = np.where(odd, vv[1], vv[0])
            opposite = np.where(odd, row[::-1], row)
            result[:, exchange] = np.maximum(even_peak, next_peak(q, high, opposite))
        else:
            for ancestor in (0, 1):
                # Sign of the power is fixed by the physical d14 or d13 parity.
                h = ((GROUPS >> (m - 2)) & 1) ^ ancestor
                high_peak = np.where(h, next_peak(q, vv[1], usual), next_peak(q, vv[0], usual))
                result[ancestor, exchange] = np.maximum(even_peak, high_peak)
    return result


def select(bounds, m):
    """Choose an order for each mirrored pair, in original subtree coordinates."""
    failed = (bounds >= LIMIT).astype(np.int64)
    pair = failed + failed[:, :, ::-1]
    flip = pair[:, 1] < pair[:, 0]
    costs = np.minimum(pair[:, 0], pair[:, 1])
    width = 1 if m == 1 else 1 << (m - 1)
    costs = costs.reshape(2, -1, width).sum(axis=2)
    ancestors = costs[1] < costs[0]
    ancestor = np.repeat(ancestors, width).astype(int)
    swap = flip[ancestor, GROUPS]
    assert np.array_equal(ancestors, ancestors[::-1]) and np.array_equal(swap, swap[::-1])
    assert m > 1 or not ancestors.any()
    orig = int(failed[0, 0].sum())
    simple = int(failed[0, flip[0].astype(int), GROUPS].sum())
    best = bounds[ancestor, swap.astype(int), GROUPS]
    assert int(np.minimum(costs[0], costs[1]).sum()) == 2 * int((best >= LIMIT).sum())
    stats = Counter(original=orig, simple=simple, failed=int((best >= LIMIT).sum()),
                    ancestors=int(ancestors.sum()), swaps=int(swap.sum()))
    # Map the chosen result into the slot order used by the remaining inverse.
    source = GROUPS ^ (ancestor * (width // 2))
    return stats, best[source], source, swap, ancestors


def propagate(q, err, bound, source, m):
    adjusted = err.copy()
    n = len(GROUPS)
    adjusted[n:2*n] = err[n + source]
    if m == 2:
        # The odd and even arms use opposite d14 orientations.
        row = adjusted[n:2*n]
        row[:] = np.maximum(row, row[::-1])
    adjusted[n//2:n] = err[n//2 + source[::2] // 2]
    # Include both d13 roots for the row-zero correction and for m=3.
    return finish_bounds(q, adjusted, bound, local=True)


def search(tight):
    totals = {m: Counter() for m in (1, 2, 3)}
    peaks = {m: (0, 0) for m in totals}
    for q in PRIMES:
        err = errors(q)
        cap = incoming16(q, err)
        if tight:
            smaller = terminal_caps(q, err)
            assert np.all(smaller <= cap)
            cap = smaller
        for m in totals:
            result, bound, source, swaps, ancestors = select(choices(q, err, cap, m), m)
            totals[m].update(result)
            if result["failed"]:
                print("Failed bound: m, field, physical d14 groups, peak", m, q,
                      np.flatnonzero(bound >= LIMIT).tolist(), bound.max())
                continue
            peak, out = propagate(q, err, bound, source, m)
            peaks[m] = max(peak, peaks[m][0]), max(out, peaks[m][1])
            if ancestors.any():
                print("Changed ancestor roots", m, q, np.flatnonzero(ancestors).tolist())
    for m in totals:
        print("m, totals, peak and carry for passing fields", m, totals[m], peaks[m])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    search(False)
    search(True)
