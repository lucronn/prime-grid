"""Replay a P q i j R U header and Z x y projections for one inverse row pair."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path

import numpy as np
from gmpy2 import iroot

from gfn_discovery_byte_projection import root, staged, threshold

B = 256
DIGIT = 128
CHUNK = DIGIT*(B+1)
LEFT = (3, 4)


def center(x, q):
    return (x+q//2) % q-q//2


def sign(k):
    return 1 if k > 0 else -1


def normalize(slots):
    """Negating either high pack can be absorbed into its free weight."""
    def flipped(a, b):
        return tuple(5 if k == 5 else k*(a if abs(k) > 2 else 1)*(b if i >= 2 else 1)
                     for i, k in enumerate(slots))
    return min(flipped(a, b) for a, b in product((-1, 1), repeat=2))


def layouts():
    # A occupies 1..4. B has three signed matches and a private positive 5.
    counts = Counter()
    for omit in range(1, 5):
        shared = [k for k in range(1, 5) if k != omit]
        for signs in product((-1, 1), repeat=3):
            signed = [k*s for k, s in zip(shared, signs, strict=True)]
            for slots in permutations(signed+[5]):
                counts[normalize(slots)] += 1
    assert counts.total() == 768
    return counts


def read_records(path):
    with path.open() as source:
        records = (line.split() for line in source if line.startswith(("P ", "Z ")))
        tag, *header = next(records)
        assert tag == "P"
        q, i, j, radius, upper = map(int, header)
        assert 0 <= i < j < 8 and 0 < radius <= upper and 2*(B+1)*upper < q
        points = []
        for tag, x, y in records:
            x, y = int(x), int(y)
            assert tag == "Z" and 0 < x <= q//2 and 0 < abs(y) <= q//2
            points.append((x, y))
    assert len(set(points)) == len(points)
    rows = staged(q, root(q, 16))
    inputs = [(a*B**k % q, b*B**k % q)
              for a, b in zip(rows[i], rows[j], strict=True) for k in range(4)]
    x, y = np.asarray(points, dtype=np.int64).reshape(-1, 2).T
    peak = np.zeros(len(x), dtype=np.int64)
    for a, b in inputs:
        peak = np.maximum(peak, abs(center(a*x+b*y, q)))
    assert np.all((peak > 0) & (peak <= DIGIT*upper))
    return q, i, j, radius, upper, inputs, x, y, (peak+DIGIT-1)//DIGIT


@dataclass(frozen=True)
class Projection:
    multipliers: tuple
    low: tuple
    peak_bound: int
    pure: int
    costs: tuple

    @property
    def lower(self):
        return max(self.peak_bound, self.pure+sum(self.costs))


def translation(low, pack, q):
    a, b = pack
    return center(sign(b)*low[abs(b)-1]-B*sign(a)*low[abs(a)-1], q)


def pair_cost(d):
    # |c| + |Bc+d| is minimized at one of the two integers around -d/B.
    def cost(c):
        return abs(c)+abs(B*c+d)
    left = -d//B
    return np.minimum(cost(left), cost(left+1))


def candidates(q, radius, upper, slots, x, y, peak_bound, stats):
    packs = LEFT, slots[2:]
    high = set(LEFT) | set(map(abs, slots[2:]))
    low = np.zeros((5, len(x)), dtype=np.int64)
    low[0], low[1] = x, B*x
    for k, value in zip(slots[:2], (y, B*y), strict=True):
        low[abs(k)-1] += sign(k)*value
    low = center(low, q)
    pure = sum(abs(low[k-1]) for k in range(1, 6) if k not in high)
    stats["pure"] += int(np.count_nonzero((pure <= radius) & (peak_bound <= radius)))
    zero = np.zeros_like(pure)
    costs = (zero, zero)
    if len(high) == 4:
        costs = tuple(pair_cost(translation(low, pack, q)) for pack in packs)
    lower = np.maximum(peak_bound, pure+costs[0]+costs[1])
    stats["first"] += int(np.count_nonzero(lower <= radius))
    return [Projection((int(x[k]), int(y[k])), tuple(map(int, low[:, k])),
                       int(peak_bound[k]), int(pure[k]), (int(costs[0][k]), int(costs[1][k])))
            for k in np.flatnonzero(lower <= upper)]


def anchor(pack, shared):
    """Choose a high coordinate that contains only this row's high weight."""
    k = int(abs(pack[0]) in shared)
    return pack[k], B**k


def weights(q, point, radius, pack, row, shared):
    slot, step = anchor(pack, shared)
    room = radius-point.pure-point.costs[1-row]
    lo, hi = -room, room
    if not shared:
        # Both coordinates are bounded. As (B+1)*radius < q/2 there
        # is no wrap in the translated equation between them.
        d = translation(point.low, pack, q)
        lo = max(lo, -((room+d)//B))
        hi = min(hi, (room-d)//B)
    offset = sign(slot)*point.low[abs(slot)-1]
    inv = pow(point.multipliers[row]*step, -1, q)
    return (np.arange(lo, hi+1, dtype=np.int64)-offset)*inv % q


def intersect(q, point, radius, pack, row, shared, choices):
    slot, step = anchor(pack, shared)
    offset = sign(slot)*point.low[abs(slot)-1]
    multiplier = point.multipliers[row]*step % q
    z = center(choices*multiplier+offset, q)
    cost = abs(z)
    if not shared:
        cost += abs(center(B*z+translation(point.low, pack, q), q))
    return choices[cost <= radius-point.pure-point.costs[1-row]]


def weight_pairs(q, first, radius, packs, shared, left, right):
    if not shared:
        yield from product(map(int, left), map(int, right))
        return
    # Avoid a large Cartesian product. Sort V by its contribution to the
    # common slot, double the circle, and query the allowable arc for each W.
    k, = shared
    def contribution(row, values):
        a, b = packs[row]
        factor = sign(a) if abs(a) == k else B*sign(b)
        return (first.multipliers[row]*factor % q)*values % q
    v = contribution(1, right)
    order = np.argsort(v)
    values = np.concatenate((v[order], v[order]+q))
    targets = q+center(-first.low[k-1]-contribution(0, left), q)
    room = radius-first.pure
    lo = np.searchsorted(values, targets-room)
    hi = np.searchsorted(values, targets+room, side="right")
    for i in np.flatnonzero(lo < hi):
        for j in range(lo[i], hi[i]):
            yield int(left[i]), int(right[order[j % len(right)]])


def vector(q, point, packs, weights):
    result = list(point.low)
    for factor, weight, (a, b) in zip(point.multipliers, weights, packs, strict=True):
        result[abs(a)-1] += sign(a)*factor*weight
        result[abs(b)-1] += B*sign(b)*factor*weight
    return tuple(center(v, q) for v in result)


def digits(n):
    lo = max(-DIGIT, -((DIGIT-n)//B))
    hi = min(DIGIT, (n+DIGIT)//B)
    for b in range(lo, hi+1):
        yield n-B*b, b


@lru_cache(maxsize=256)
def representations(q, weight, target):
    # Exhaust every high chunk, including both decompositions at a tie.
    high = np.arange(-CHUNK, CHUNK+1, dtype=np.int64)
    low = center(target-high*weight, q)
    return tuple(l+h for i in np.flatnonzero(abs(low) <= CHUNK)
                 for l in digits(int(low[i])) for h in digits(int(high[i])))


def exact(q, slots, inputs, w, v):
    if not w or not v:
        # At zero weight every coefficient would fit the low chunk alone.
        row = 0 if not w else 1
        assert any(abs(center(z[row], q)) > CHUNK for z in inputs)
        return False
    coefficients = (1, B, v, B*v)
    inv = pow(coefficients[slots.index(5)], -1, q)
    shared = [(abs(k)-1, sign(k)*c) for k, c in zip(slots, coefficients, strict=True) if k != 5]
    for a, b in inputs:
        for choices in representations(q, w, a):
            known = sum(choices[i]*c for i, c in shared)
            if abs(center((b-known)*inv, q)) <= DIGIT:
                break
        else:
            return False
    return True


def fallback(q, first, radius, slots, inputs, packs, choices):
    """Exhaust both weight lists at one input without a second-vector bound."""
    left, right = max(inputs, key=lambda pair: min(abs(center(z, q)) for z in pair))
    assert min(abs(center(z, q)) for z in (left, right)) > CHUNK
    shared = [(i, k) for i, k in enumerate(slots) if k != 5]
    index = defaultdict(list)
    for w in map(int, choices[0]):
        for digits_a in representations(q, w, left):
            key = tuple(digits_a[abs(k)-1] for _, k in shared)
            index[key].append(w)
    for v in map(int, choices[1]):
        for digits_b in representations(q, v, right):
            key = tuple(sign(k)*digits_b[i] for i, k in shared)
            for w in index.get(key, ()):
                if sum(map(abs, vector(q, first, packs, (w, v)))) <= radius:
                    yield w, v


def replay(q, radius, upper, slots, pool, inputs, stats):
    packs = LEFT, slots[2:]
    shared = set(LEFT) & set(map(abs, packs[1]))
    if len(shared) == 2:
        assert all(p.lower > radius for p in pool)
        return
    volume = 120*q**3
    survivors = set()
    for first in pool:
        if first.lower > radius:
            continue
        bound = int(iroot(volume//first.lower, 4)[0])
        if bound > upper:
            stats["long"] += 1
            choices = [weights(q, first, radius, pack, i, shared) for i, pack in enumerate(packs)]
            for pair in fallback(q, first, radius, slots, inputs, packs, choices):
                stats["fallback"] += 1
                survivors.add(pair)
            continue
        cap = bound
        seconds = [p for p in pool if p is not first and p.lower <= cap]
        if not seconds:
            continue
        stats["pairs"] += len(seconds)
        choices = [weights(q, first, radius, pack, i, shared) for i, pack in enumerate(packs)]
        for second in seconds:
            left = intersect(q, second, cap, packs[0], 0, shared, choices[0])
            if not len(left):
                continue
            right = intersect(q, second, cap, packs[1], 1, shared, choices[1])
            if not len(right):
                continue
            before = stats["norm"]
            for w, v in weight_pairs(q, first, radius, packs, shared, left, right):
                u = vector(q, first, packs, (w, v))
                t = vector(q, second, packs, (w, v))
                n, m = sum(map(abs, u)), sum(map(abs, t))
                if n > radius or m > cap:
                    continue
                stats["norm"] += 1
                survivors.add((w, v))
                if n < first.peak_bound or m < second.peak_bound:
                    continue
                stats["peak"] += 1
                if n > m or n*m**4 > volume:
                    continue
                if all(a*m == b*n for a, b in zip(u, t, strict=True)) or all(
                        a*m == -b*n for a, b in zip(u, t, strict=True)):
                    continue
                stats["minima"] += 1
            stats["norm_pairs"] += int(stats["norm"] > before)
    stats["checked"] += len(survivors)
    for w, v in sorted(survivors):
        if exact(q, slots, inputs, w, v):
            stats["exact"] += 1
            print("winner", slots, w, v)


def main(path, selected, expected=None):
    q, i, j, radius, upper, inputs, x, y, peaks = read_records(path)
    if expected:
        assert (q, i, j) == expected
        assert radius == threshold(q, 2, 5)//DIGIT and upper == 110*radius//100
    print("pair", q, i, j, "R", radius, "U", upper, "records", len(x))
    maps = layouts()
    if selected:
        key = normalize(selected)
        if key not in maps:
            raise ValueError("expected three signed slots from 1..4 and private +5")
        maps = {key: maps[key]}
    totals = [Counter() for _ in range(3)]
    for slots, multiplicity in sorted(maps.items()):
        h = len(set(LEFT) & set(map(abs, slots[2:])))
        stats = totals[h]
        stats["layouts"] += 1
        stats["signed"] += multiplicity
        pool = candidates(q, radius, upper, slots, x, y, peaks, stats)
        if any(p.lower <= radius for p in pool):
            replay(q, radius, upper, slots, pool, inputs, stats)
    # All counts after 'signed' refer to canonical layouts. A pair is
    # ordered. 'norm' counts (first, second, W, V), 'norm_pairs' counts
    # (first, second) with a hit, and 'checked' deduplicates by (layout,W,V).
    keys = ("layouts signed pure first long fallback pairs norm_pairs "
            "norm peak minima checked exact").split()
    for h, stats in enumerate(totals):
        if stats["layouts"]:
            print("h", h, *(f"{key}={stats[key]}" for key in keys))
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("--layout", nargs=4, type=int, help="restrict to this signed B layout's orbit")
    args = parser.parse_args()
    main(args.records, args.layout)
