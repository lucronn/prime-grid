"""Bound how many axis seeds may be omitted from the public 40-bit inventory."""

from argparse import ArgumentParser
from itertools import combinations
from fractions import Fraction
from math import ceil, gcd, prod
from pathlib import Path

import numpy as np

from gfn_family_four_prune import FLOOR, REFERENCE, addresses, enumerate_mask, even, load
from gfn_family_four_roots import groups


def casualties(table, keys, removed, size):
    """Exactly those products whose every appearance loses at least one endpoint."""
    rows, cols = (np.logical_and.reduce([axis % p != 0 for p in drop])
                  if drop else np.ones(len(axis), dtype=bool)
                  for axis, drop in zip(keys, removed, strict=True))
    retained = np.zeros(size+1, dtype=bool)
    retained[table[np.ix_(rows, cols)]] = True
    return ~retained[:size]


def supports(table, keys, seeds, size):
    """Singleton losses via counts of addresses, indexed by (side, prime)."""
    total = np.bincount(table.ravel(), minlength=size+1)[:size]
    assert total.min() > 0
    result = {}
    for side, axis in enumerate(keys):
        by_line = table if side == 0 else table.T
        for p in seeds[side]:
            ranks = by_line[axis % p == 0].ravel()
            count = np.bincount(ranks, minlength=size+1)[:size]
            assert np.all(count <= total)
            result[side, p] = np.flatnonzero(count == total).astype(np.int32)
    return result


def certificate(mandatory, size, cap):
    """Allocate each product to at most one label that must be kept to save it."""
    order = sorted(mandatory, key=lambda p: (len(mandatory[p]), p))
    assigned = np.zeros(size, dtype=bool)
    charges = []
    for p in order:
        ranks = mandatory[p]
        fresh = ranks[~assigned[ranks]][:cap]
        assigned[fresh] = True
        charges.append(len(fresh))
    assert sum(charges) == assigned.sum()
    return order, np.cumsum(sorted(charges))


def possible_choices(mandatory, order, size, k, budget, *, report=True):
    """Enumerate a superset of the feasible k-subsets using pairwise loss bounds."""
    labels = [p for p in order if len(mandatory[p]) <= budget]
    if len(labels) < k:
        return []
    overlap = np.zeros((len(labels), len(labels)), dtype=np.int64)
    marker = np.zeros(size, dtype=bool)
    amounts = np.array([len(mandatory[p]) for p in labels])
    for i, p in enumerate(labels):
        marker[mandatory[p]] = True
        for j in range(i):
            overlap[i, j] = np.count_nonzero(marker[mandatory[labels[j]]])
        marker[mandatory[p]] = False

    # Fix a descending prefix. To bound the rest, charge the future labels
    # in ascending order. Thus only lower-index intersections are needed
    # in addition to overlaps with the already-chosen larger indices.
    ranked = np.sort(overlap, axis=1)[:, ::-1]
    penalties = [np.zeros_like(amounts)]
    penalties.extend(ranked[:, :k-1].cumsum(axis=1).T)
    visits = 0

    def extend(prefix, remaining, room):
        nonlocal visits
        visits += 1
        needed = k-len(prefix)
        if not needed:
            yield prefix
            return
        bound = np.maximum(0, remaining-penalties[needed-1][:len(remaining)])
        if np.sort(bound)[:needed].sum() > room:
            return
        for i in range(needed-1, len(remaining)):
            cost = max(0, remaining[i])
            if cost <= room:
                yield from extend(prefix+[labels[i]], remaining[:i]-overlap[i, :i], room-cost)

    if report:
        first = np.maximum(0, amounts-penalties[k-1])
        print("Ordered pair loss floor", k, np.sort(first)[:k].sum())
    choices = list(extend([], amounts, budget))
    if report:
        print("Cardinality, branches, possible sets", k, visits, len(choices))
    return choices


def witness(name, live, table, keys, drop):
    """Check the entire set by sorting the remaining products independently."""
    masks = [np.array([all(int(n) % p for p in primes) for n in axis])
             for axis, primes in zip(keys, drop, strict=True)]
    x, y = (a[m] for a, m in zip(keys, masks, strict=True))
    kept = ~casualties(table, keys, drop, len(live))
    assert np.array_equal(kept, enumerate_mask(x, y, live)) and kept.sum() >= FLOOR
    print(name, "retained keys, survivors, removed", len(x), len(y), kept.sum(), drop)


def side_minima(live, table, keys, losses):
    size = len(live)
    budget = size-FLOOR
    for side, cap in enumerate((52397, 48625)):
        subset = {key: a for key, a in losses.items() if key[0] == side}
        order, lower = certificate(subset, size, cap)
        assert lower[10] > budget
        print("Side, cap, eleven-loss floor", side, cap, lower[10])
        if side == 0:
            witness("Left", live, table, keys, ([p for _, p in order[:10]], []))
        else:
            cheapest = [p for _, p in order[:10]]
            greedy = size-casualties(table, keys, ([], cheapest), size).sum()
            print("Right ten cheapest", greedy)
            assert greedy < FLOOR
            for trial in possible_choices(subset, order, size, 10, budget):
                drop = ([], [p for _, p in trial])
                if casualties(table, keys, drop, size).sum() <= budget:
                    witness("Right", live, table, keys, drop)
                    before = set(cheapest)
                    after = set(drop[1])
                    assert before-after == {421} and after-before == {347}
                    shared = before & after
                    common = casualties(table, keys, ([], list(shared)), size)
                    for p in (421, 347):
                        overlap = [int(v) for v in keys[1] if v % p == 0
                                   and any(v % q == 0 for q in shared)]
                        extra = casualties(table, keys, ([], [*shared, p]), size)
                        print("Right marginal loss, shared keys", p, (extra & ~common).sum(), overlap)
                    break
            else:
                raise AssertionError("No right-side witness")

    order = sorted(losses, key=lambda p: (len(losses[p]), p))
    assert not possible_choices(losses, order, size, 12, budget)
    drop = [[p for side, p in order[:11] if side == a] for a in (0, 1)]
    witness("Combined", live, table, keys, drop)


def common_choices(live, table, keys, right):
    size = len(live)
    budget = size-FLOOR
    common = {p: np.flatnonzero(live % p == 0).astype(np.int32) for p in right}
    order = sorted(common, key=lambda p: (len(common[p]), p))
    assert not possible_choices(common, order, size, 8, budget)
    witness("Both", live, table, keys, (order[:7], order[:7]))
    choices = possible_choices(common, order, size, 7, budget)
    lost = np.zeros(size, dtype=bool)
    valid = []
    for trial in choices:
        lost.fill(False)
        for p in trial:
            lost[common[p]] = True
        if lost.sum() <= budget:
            valid.append((trial, [common[p] for p in trial], int(lost.sum())))
    print("Valid sevens, best survivors", len(valid), size-min(n for _, _, n in valid))
    assert len(valid) == 75 and size-min(n for _, _, n in valid) == 3_685_369
    return valid, order[:7]


def joint_limit(valid, losses, size):
    """With seven shared omissions, test if eleven labeled omissions still fit."""
    mask = np.zeros(size, dtype=bool)
    pairs = 0
    min_excess = size
    maximum = 0
    for primes, groups_lost, count in valid:
        mask.fill(False)
        for ranks in groups_lost:
            mask[ranks] = True
        room = size-FLOOR-count
        omitted = sum(p in primes for _, p in losses)
        assert omitted in (9, 10)
        # Any further omission must fit by itself after the seven are charged.
        options = []
        for (_, p), hits in losses.items():
            if p not in primes and len(hits) <= size-FLOOR:
                fresh = ~mask[hits]
                if np.count_nonzero(fresh) <= room:
                    options.append(hits[fresh])
        assert not options or omitted == 9
        maximum = max(maximum, omitted+bool(options))
        for a, b in combinations(options, 2):
            pairs += 1
            excess = len(np.union1d(a, b))-room
            assert excess > 0
            min_excess = min(min_excess, excess)
    assert maximum == 10
    print("Seven omitted, residual pairs, smallest excess, maximum labels", pairs,
          min_excess, maximum)
    # One lane per distinct prime, an extra inverse of two, one more per
    # group of up to six other primes used on both axes.
    lower = min(u+1+ceil(((149 if u == 75 else 148)-u-1)/6) for u in range(75, 83))
    assert lower == 89
    print("Lower bound on ladder count", lower)


def recovery(blocks, wide):
    """Check three parallel product layers with exact multiplicative labels."""
    sizes = np.zeros(3, dtype=int)
    for index, block in enumerate(blocks):
        z = Fraction(1, prod(block))
        a, b, c, d = block[:4]
        if len(block) == 4:
            ab, cd = a*b, c*d
            zab, zcd = z*ab, z*cd
            results = [zcd*b, zcd*a, zab*d, zab*c]
            sizes += (2, 2, 4)
        elif len(block) == 5:
            e = block[4]
            ab, cd, ez = a*b, c*d, e*z
            abcd, abez, cdez = ab*cd, ab*ez, cd*ez
            results = [cdez*b, cdez*a, abez*d, abez*c, abcd*z]
            sizes += (3, 3, 5)
        elif index < wide:
            e, f = block[4:]
            ab, ac, bc, de, df, ef, za, zd = a*b, a*c, b*c, d*e, d*f, e*f, z*a, z*d
            left, right = za*bc, zd*ef
            results = [right*bc, right*ac, right*ab, left*ef, left*df, left*de]
            sizes += (8, 2, 6)
        else:
            e, f = block[4:]
            cd, ef, za, zb = c*d, e*f, z*a, z*b
            zab, cdef, suffix = za*b, cd*ef, [d*ef, c*ef, cd*f, cd*e]
            results = [zb*cdef, za*cdef]+[zab*t for t in suffix]
            sizes += (4, 6, 6)
        assert results == [Fraction(1, p) for p in block]
    print("Wide sextets, layer sizes, products, 32-lane batches",
          wide, *sizes, sum(sizes), sum((sizes+31)//32))


def construct(seeds, omitted):
    """A compatible grouping after the seven cheapest shared omissions."""
    active = [p for p in seeds if p not in omitted]
    blocks = [active[j::13] for j in range(1, 14)]
    assert active[0] == 2 and len(active) == 75 and max(active)**8 < 1 << 87
    assert list(map(len, blocks)) == [6]*9+[5]*4
    original = [[seeds[i] for i in group] for group in groups()]
    recovery(original, 0)
    recovery(original, 3)
    recovery(blocks, 1)
    products = [prod(block) for block in blocks]
    low = min(products)
    bound = Fraction(1, 4)+Fraction(2, low)+Fraction(1 << 55, low**2)
    assert bound < Fraction(251, 1000) and 6*max(products) < 1 << 64
    radix = 1 << 87
    tests = 0
    for group, product in zip(blocks, products, strict=True):
        digits = {}
        for p in group:
            d = product//p
            digits[p] = []
            for r in range(p):
                value = ((r << 24)+1)*d % p
                digit = -radix*pow(value, -1, p) % p if value else 0
                assert (digit == 0) == (value == 0)
                assert not value or (value*digit+radix) % p == 0
                digits[p].append(d*digit)
        for t in (257, 65536, 2**48-1, 2**49+21, 2**57-1, 2**60+517, 2**61-1):
            q = (t << 24)+1
            if gcd(q, product) != 1:
                continue
            h = sum(digits[p][t % p] for p in group)
            for m in (4, 2, 1):
                if h >= m*product:
                    h -= m*product
            x = q*h*pow(product, -1, radix) % radix
            assert 0 <= h < product and product*x == radix+h*q and x*x < radix*q
            assert x % q == radix*pow(product, -1, q) % q
            tests += 1
    print("Group product range, CRT entries, checked starts", low, max(products),
          sum(active[1:]), tests)
    lengths = [20]*len(active)+[17]+[23]*len(blocks)
    print("Realized lanes, scalar squares, warp rounds", len(lengths), sum(lengths),
          sum(max(lengths[i:i+32]) for i in range(0, len(lengths), 32)))


def inspect_groups(live, table, keys, left):
    covered = []
    for j, group in enumerate(groups(), 1):
        primes = [left[i] for i in group]
        covered.extend(primes)
        inverse = casualties(table, keys, (primes, ()), len(live))
        both = casualties(table, keys, (primes, primes), len(live))
        check = np.zeros(len(live), dtype=bool)
        for p in primes:
            check |= live % p == 0
        assert np.array_equal(both, check) and not np.any(inverse & ~both)
        print("Group, inverse-only survivors, both, primes", j,
              len(live)-inverse.sum(), len(live)-both.sum(), *primes)
    assert sorted(covered) == left[1:]


def small_cases():
    keys = [np.array(values, dtype="<u8") for values in
            ([2, 3, 4, 5, 6, 10, 12, 15], [2, 3, 5, 6, 8, 9, 10, 15])]
    seeds = [[2, 3, 5]]*2
    products = np.multiply.outer(*keys)
    trials = 0
    for live in (np.unique(products), np.unique(products)[::2]):
        table = addresses(*keys, live)
        losses = supports(table, keys, seeds, len(live))
        labels, lower = certificate(losses, len(live), 7)
        for k in range(1, len(labels)+1):
            budget = 2*len(live)//3
            options = possible_choices(losses, labels, len(live), k, budget, report=False)
            permitted = {frozenset(v) for v in options}
            for selected in combinations(labels, k):
                drop = [[p for side, p in selected if side == a] for a in (0, 1)]
                actual = casualties(table, keys, drop, len(live))
                expected = {a*b for a in keys[0] for b in keys[1]
                            if all(a % p for p in drop[0]) and all(b % p for p in drop[1])}
                assert set(live[~actual]) == expected.intersection(live)
                assert actual.sum() >= lower[k-1]
                if actual.sum() <= budget:
                    assert frozenset(selected) in permitted
                if k == 1:
                    assert np.array_equal(np.flatnonzero(actual), losses[selected[0]])
                trials += 1
    print("Exhaustive small selections", trials)


def main(path):
    live = load(path, "<u8", REFERENCE[40][2])
    axes = even.axes()
    keys = [np.array(list(axis), dtype="<u8") for axis in axes]
    seeds = [sorted({p for row in axis.values() for p in row}) for axis in axes]
    left, right = seeds
    assert left == right[:77] and left[0] == 2 and len(right) == 82
    table = addresses(*keys, live)
    valid, omitted = common_choices(live, table, keys, right)
    losses = supports(table, keys, seeds, len(live))
    assert all(len(losses[a, 2]) > len(live)-FLOOR for a in (0, 1))
    print("Budget, inverse 2, forward 2", len(live)-FLOOR, *(len(losses[a, 2]) for a in (0, 1)))
    side_minima(live, table, keys, losses)
    joint_limit(valid, losses, len(live))
    construct(right, omitted)
    inspect_groups(live, table, keys, left)
    small_cases()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all inventory checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    main(parser.parse_args().live)
