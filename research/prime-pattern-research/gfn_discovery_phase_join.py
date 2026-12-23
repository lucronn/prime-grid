"""Fold floors for natural length-16 schedules with 31 nonunit arms.

Treat each parity of the first three forward layers separately. Mask bits
follow the eight positions within each parity, in forward layer order.
See gfn_discovery_phase_join.md for the entry and exit contracts.
"""

from collections import Counter
from functools import lru_cache
from itertools import product

from gfn_discovery_phase_folds import K, LIMIT, Q, alternating, biased, weighted
from gfn_skip_twiddle_cut import angle, constraints


HALF = Q//2
LOW_BITS = {1: 0x55, 2: 0x33, 4: 0x0f}


def optimal_masks(order, parity):
    """Recover every minimum-cost arm pattern under the fixed endpoint phases."""
    rows = list(constraints(order, parity))
    domains = [set() for _ in range(4)]

    def spread(i, label, seen):
        domains[i].add(label % order)
        for a, b, x, y, _ in rows:
            if i == a and b not in seen:
                spread(b, label+x-y, seen | {b})
            if i == b and a not in seen:
                spread(a, label+y-x, seen | {a})

    for a, b, x, y, fixed in rows:
        for label in fixed:
            spread(a, label-x, {a})
            spread(b, label-y, {b})

    costs = Counter()
    choices = {}
    for row, (a, b, x, y, fixed) in enumerate(rows):
        for i, j in product(domains[a], domains[b]):
            votes = [(i+x) % order, (j+y) % order, *(v % order for v in fixed)]
            count = max(votes.count(v) for v in votes)
            costs[a, b, i, j] += 4-count
            choices[row, i, j] = [tuple(u != v for u in votes) for v in set(votes)
                                  if votes.count(v) == count]

    def paths(i, j, mid):
        prices = {z: costs[0, mid, i, z]+costs[mid, 3, z, j] for z in domains[mid]}
        least = min(prices.values())
        return least, [z for z, c in prices.items() if c == least]

    minimum = (12, 19)[parity]
    result = set()
    for i, j in product(domains[0], domains[3]):
        a, left = paths(i, j, 1)
        b, right = paths(i, j, 2)
        assert a+b >= minimum
        if a+b > minimum:
            continue
        for u, v in product(left, right):
            labels = (i, u, v, j)
            stars = [choices[t, labels[h], labels[k]] for t, (h, k, *_) in enumerate(rows)]
            for options in product(*stars):
                masks = [0]*4
                for t, (x, y, z, w) in enumerate(options[:4]):
                    p = t//2+2*(t % 2)
                    masks[0] |= (z << p) | (w << (p+4))
                    masks[1] |= (x << p) | (y << (p+4))
                for t, (x, y, z, w) in enumerate(options[4:]):
                    masks[2] |= (x+2*y) << (2*t)
                    masks[3] |= (z+2*w) << (2*t)
                assert sum(m.bit_count() for m in masks) == minimum
                result.add(tuple(masks))
    return result


def centered(radius):
    """Magnitude of the rounded unit reduction at quotient four."""
    assert Q-1 <= radius < LIMIT
    return K//2+(1+(radius >= 3*K//2))*(Q-K)


def treated(radius, paid, generic):
    if not generic:
        return HALF
    return weighted(Q, radius) if paid else centered(radius)


@lru_cache(None)
def internal(masks, entry, inverse, generic, *, ideal_unit=False):
    """Three internal transitions. Each DP state records blocked output wires."""
    strides = (1, 2, 4) if inverse else (4, 2, 1)
    minima = [entry]*8
    frontier = {0: 0}
    for w, stride in zip(masks, strides, strict=True):
        arms = [HALF if ideal_unit and not (w >> i & 1) else treated(x, (w >> i) & 1, generic)
                for i, x in enumerate(minima)]
        blocked = sum(1 << i for i, x in enumerate(minima) if x+arms[i ^ stride] >= LIMIT)
        minima = [x+arms[i ^ stride] for i, x in enumerate(arms)]
        following = {}
        for previous, price in frontier.items():
            eligible = 255 & ~(previous | blocked | w)
            # Each chosen pair keeps one plain input. Either choice forces
            # both outputs to be treated before their next addition.
            pairs = (eligible | (eligible >> stride)) & LOW_BITS[stride]
            chosen = pairs
            while True:
                cost = price+8-w.bit_count()-chosen.bit_count()
                busy = chosen | (chosen << stride)
                if busy not in following or cost < following[busy]:
                    following[busy] = cost
                if not chosen:
                    break
                chosen = (chosen-1) & pairs
        frontier = following
    # Give each final forward partner the smallest allowed treated radius.
    blocked = sum(1 << i for i, x in enumerate(minima) if x+HALF >= LIMIT)
    return tuple((busy | blocked, c) for busy, c in frontier.items())


def floors(families, forward, inverse, generic):
    """Grant all inverse exit corrections and both output contracts free."""
    exits = []
    inverse_floors = []
    for patterns in families:
        candidates = {}
        joins = []
        for masks in patterns:
            backward = internal(masks[:0:-1], inverse, True, generic)
            joins.append(min(c for _, c in backward))
            for busy, c in internal(masks[:3], forward, False, generic):
                # Start with all plain arms folded, then release at most
                # one per final butterfly across the two parity classes.
                eligible = 255 & ~(busy | masks[3])
                price = c+8-masks[3].bit_count()
                if eligible not in candidates or price < candidates[eligible]:
                    candidates[eligible] = price
        exits.append(candidates)
        inverse_floors.append(min(joins))
    splits = min(a+b-(x | y).bit_count() for x, a in exits[0].items()
                 for y, b in exits[1].items())
    internal.cache_clear()
    return splits, tuple(inverse_floors)


def witness(order):
    """Construct the nonunit masks independently from the actual phase labels."""
    k = order//4
    phases = ((0, 1+k, -8, 3, -8, -8, -8, -8),
              (0, 1+k, 2, 3, 0, 1+k, 2+k, 3),
              (0, 1, 0, 1+k, 0, 1+k, 0, 1+k),
              (0,)*8)
    old = [0]*16
    masks = [[], []]
    for layer, row in enumerate(phases):
        stride = 8 >> layer
        paid = [False]*16
        for pair, phase in enumerate(row):
            group, offset = divmod(pair, stride)
            i = 2*group*stride+offset
            j = i+stride
            paid[i] = (phase-old[i]) % order != 0
            paid[j] = (phase+angle(order, layer, group)-old[j]) % order != 0
            old[i] = old[j] = phase
        for parity in range(2):
            masks[parity].append(sum(1 << i for i, v in enumerate(paid[parity::2]) if v))
    return tuple(map(tuple, masks))


def replay(entry, masks, folds, generic):
    """Use actual radius propagation, with no blocked-wire approximation."""
    values = [entry]*8
    for stride, mask, fold in zip((1, 2, 4), masks[:0:-1], folds, strict=True):
        assert not mask & fold
        for i, x in enumerate(values):
            if (mask | fold) & (1 << i):
                values[i] = treated(x, mask & (1 << i), generic)
        values = [x+values[i ^ stride] for i, x in enumerate(values)]
        assert max(values) < LIMIT
    return sum(x.bit_count() for x in folds)


def main():
    assert 4*HALF >= LIMIT
    initial = LIMIT-HALF
    families = tuple(optimal_masks(32, p) for p in (0, 1))
    assert tuple(map(len, families)) == (768, 4096)
    example = witness(32)
    for d in range(1, 15):
        order = 16 << d
        if d > 1:
            assert tuple(optimal_masks(order, p) for p in (0, 1)) == families
        assert witness(order) == example and all(example[p] in families[p] for p in (0, 1))
    print("Orders 32 through 2^18, even and odd pattern counts", *map(len, families))
    print("Forward masks by parity", example)

    split, joins = floors(families, initial, initial, False)
    assert (split, joins) == (16, (12, 7))
    print("Treated radius floor, forward and inverse", split, joins)
    forward = alternating(Q)
    inverse = Q+2*((Q+3)//4)
    print("Depth, forward entry, inverse entry, generic forward and inverse, paired floor")
    for d in (13, 9, 5, 1):
        start = forward[d-1]
        assert min(start, inverse) >= initial
        split, joins = floors(families, start, inverse, True)
        odd = (5, 208, 3) if d == 13 else (5, 214, 48)
        actual = (replay(inverse, example[0], (255, 84, 1), True),
                  replay(inverse, example[1], odd, True))
        assert joins == actual
        print(d, start, inverse, split, joins, 6*31+2*(split+sum(joins)))
        for step in range(4):
            inverse = biased(Q, inverse, inverse, step % 2 == 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable phase and range checks")
    main()
