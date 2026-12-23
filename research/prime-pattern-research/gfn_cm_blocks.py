"""Pairwise Boolean rules and exact upper bounds on grouped midpoint signs."""

from collections import Counter
from functools import partial
from hashlib import sha256
from itertools import combinations, product
from math import prod

import numpy as np

from gfn_cm_trees import (
    LAWS, SCALE, Stratum, best_ratio, panel, relative_entropy, totals, transfer_report,
)


TRIPLES = sorted(LAWS)
SINGLES = sorted(set(range(48)).difference(*TRIPLES))
SIZES = (4,)*len(TRIPLES)+(2,)*len(SINGLES)


def algebra():
    """Enumerate four-bit truth tables and their real multilinear expansions."""
    tables = np.arange(65536, dtype=np.int32)[:, None]
    coefficients = (tables >> np.arange(16, dtype=np.int32)) & 1
    for i in (1, 2, 4, 8):
        for j in range(16):
            if j & i:
                coefficients[:, j] -= coefficients[:, j-i]
    high = [j for j in range(16) if j.bit_count() > 2]
    pairs = [j for j in range(16) if j.bit_count() == 2]
    quadratic = coefficients[~coefficients[:, high].any(axis=1)]
    tally = Counter()
    cycles = set()
    for row in quadratic:
        edges = {j for j in pairs if row[j]}
        assert any(all(edge & cover for edge in edges) for cover in pairs)
        matching = any(15-j in edges for j in edges)
        if matching:
            assert len(edges) == 4
            assert all(sum(bool(edge & i) for edge in edges) == 2 for i in (1, 2, 4, 8))
            cycles.add(tuple(sorted(edges)))
        tally[len(edges), matching] += 1
    assert len(cycles) == 3
    # On a third level of vertex 1, retain the path 2--3--4.
    points = list(product((-1, 1), repeat=3))
    extensions = 0
    for left, right in product((-1, 1), repeat=2):
        allowed = set()
        for values in product((-1, 1), repeat=8):
            moments = [sum(v*prod(t[i] for i in indices) for t, v in zip(points, values))
                       for indices in ((0, 1), (1, 2), (0, 2), (0, 1, 2))]
            if moments == [4*left, 4*right, 0, 0]:
                allowed.add(values)
        expected = {tuple((b*(left*a+right*c)+s*(left*a-right*c))//2 for a, b, c in points)
                    for s in (-1, 1)}
        assert allowed == expected
        extensions += len(allowed)
    # At 000 no pair certifies not-all-equal. A four-level address uses all five inputs.
    for pair in combinations(range(3), 2):
        assert any(len(set(bits)) == 2 and not any(bits[i] for i in pair)
                   for bits in product(range(2), repeat=3))
    for selector in range(4):
        bits = [0]*4
        bits[selector] = 1
        assert bits[selector] != bits[(selector+1) % 4]
    print("Quadratic tables, edge profile, extensions", len(quadratic), dict(tally), extensions)


def grouped(row):
    levels = [((row >> i) & 1)+2*((row >> j) & 1) for i, j, _ in TRIPLES]
    levels.extend((row >> i) & 1 for i in SINGLES)
    return levels


def counts(rows, sizes):
    """Bitsets for the outcomes of every group, then their three-way intersections."""
    offsets = np.cumsum((0,)+sizes[:-1]).tolist()
    bits = [0]*sum(sizes)
    for index, row in enumerate(rows):
        mark = 1 << index
        for start, value in zip(offsets, row, strict=True):
            bits[start+value] |= mark
    result = np.empty((len(bits),)*3, dtype=np.int32)
    for i, a in enumerate(bits):
        for j in range(i+1):
            pair = a & bits[j]
            values = [(pair & b).bit_count() for b in bits[:j+1]]
            result[i, j, :j+1] = result[j, i, :j+1] = values
            result[i, :j+1, j] = result[j, :j+1, i] = values
            result[:j+1, i, j] = result[:j+1, j, i] = values
    return result


def optimize(scores, *, fixed, sizes=SIZES):
    """The first 'fixed' questions are the same on every path."""
    offsets = np.cumsum((0,)+sizes[:-1])
    ranges = [range(start, start+size) for start, size in zip(offsets, sizes, strict=True)]
    last = np.add.reduceat(scores, offsets, axis=2)
    if fixed == 3:
        total = np.add.reduceat(np.add.reduceat(last, offsets, axis=1), offsets, axis=0)
        i, j, k = np.unravel_index(total.argmax(), total.shape)
        return total[i, j, k], list(product(ranges[i], ranges[j], ranges[k]))
    second = np.add.reduceat(last.max(axis=2), offsets, axis=1)
    if fixed == 2:
        total = np.add.reduceat(second, offsets, axis=0)
        root, next_group = np.unravel_index(total.argmax(), total.shape)
    else:
        total = np.add.reduceat(second.max(axis=1), offsets, axis=0)
        root = total.argmax()
    leaves = []
    for i in ranges[root]:
        if fixed == 1:
            next_group = second[i].argmax()
        for j in ranges[next_group]:
            end = last[i, j].argmax()
            leaves.extend((i, j, k) for k in ranges[end])
    return total.max(), leaves


def direct(samples, n, fixed):
    """Literal conditioning and maximization with a prescribed initial sequence."""
    def solve(rows, prefix, depth):
        if depth == 3:
            return max(0, sum(weight for _, weight in rows))
        choices = prefix[depth:depth+1] if depth < len(prefix) else range(n)
        best = 0
        for j in choices:
            branches = {}
            for row, weight in rows:
                branches.setdefault(row[j], []).append((row, weight))
            best = max(best, sum(solve(branch, prefix, depth+1) for branch in branches.values()))
        return best

    return max(solve(samples, prefix, 0) for prefix in combinations(range(n), fixed))


def audit(pos, neg):
    indices = (0, 1, 6, 7)
    sizes = tuple(SIZES[i] for i in indices)
    small = [tuple(row[i] for i in indices) for row in pos[:13]+neg[:25]]
    scores = np.maximum(7*counts(small[:13], sizes)-4*counts(small[13:], sizes), 0)
    samples = [(row, 7 if i < 13 else -4) for i, row in enumerate(small)]
    for fixed in (1, 2, 3):
        best, leaves = optimize(scores, fixed=fixed, sizes=sizes)
        assert best == sum(scores[leaf] for leaf in leaves) == direct(samples, len(sizes), fixed)


def support(pc):
    ranges = [slice(start, start+size) for start, size in zip(np.cumsum((0,)+SIZES[:-1]), SIZES)]
    missing = affected = worst = failures = total = 0
    for i, j, k in combinations(range(len(SIZES)), 3):
        subset = (ranges[i], ranges[j], ranges[k])
        empty = pc[subset] == 0
        total += empty.size
        if not empty.any():
            continue
        affected += 1
        count = int(empty.sum())
        missing += count
        worst = max(worst, count)
        # Check intersection of third-coordinate supports for all pairs of rows.
        for axis in range(3):
            occupied = np.moveaxis(~empty, axis, -1).reshape(-1, empty.shape[axis])
            failures += int(not (occupied @ occupied.T).all())
    assert total == 89920 and failures == 0
    print("Cells, missing, affected triples, worst, overlap failures",
          total, missing, affected, worst, failures)


def binarizations():
    maps, first = [], []
    offset = 0
    for size in SIZES:
        first.append(len(maps))
        for tail in product((-1, 1), repeat=size-1):
            if all(v == 1 for v in tail):
                continue
            vector = [0]*sum(SIZES)
            vector[offset:offset+size] = [1, *tail]
            maps.append(vector)
        offset += size
    return np.array(maps, dtype=np.int64), first


def graph_bound(data, rare, d, reference):
    """Compare star, triangle and cycle at one common price in both strata."""
    p, q = totals(data, rare)
    c = 49999
    reward, tax, target = SCALE*q, d*p, c*p*q
    if reference is not None:
        hits, count = reference[:2]
        reward, tax, target = c*q+d*count, d*hits, c*q*hits
    maps, first = binarizations()
    offsets = np.cumsum((0,)+SIZES[:-1])
    bound4 = 0
    ratios = []
    for s in data:
        unit = reward if rare else reward-tax
        matrix = np.multiply(s.prime, unit, dtype=np.int64)
        matrix -= np.multiply(s.composite, tax, dtype=np.int64)
        pair = np.diagonal(matrix, axis1=1, axis2=2)
        one = np.add.reduceat(np.maximum(pair, 0), offsets, axis=1).max(axis=1)
        star = np.add.reduceat(one, offsets).max()
        triangle = optimize(np.maximum(matrix, 0), fixed=3)[0]
        cut = np.abs(maps @ pair @ maps.T)
        edges = np.maximum.reduceat(np.maximum.reduceat(cut, first, axis=1), first, axis=0)
        four = np.sort(np.triu(edges, 1).ravel())[-4:].sum()
        cycle4 = 2*(unit*s.positives-tax*s.negatives)+four
        bound4 += max(4*star, 4*triangle, cycle4)+4*(unit*s.zero_prime-tax*s.zero_composite)
        ratios.append((round(float(star/triangle), 5), round(float(cycle4/(4*triangle)), 5)))
    print("Star and cycle / triangle by stratum, total slack x4", ratios, 4*target-bound4)
    return bound4 <= 4*target


def apply_groups(rows, zeros, tree):
    strata = []
    offsets = np.cumsum((0,)+SIZES[:-1]).tolist()
    for group, leaves in enumerate(tree, 1):
        required = [set(leaf) for leaf in leaves]
        kept = list(zeros[group])
        for label, samples in enumerate(rows[group]):
            for row in samples:
                values = {offset+value for offset, value in zip(offsets, grouped(row), strict=True)}
                kept[label] += any(leaf <= values for leaf in required)
        all_count = sum(map(len, rows[group]))+sum(zeros[group])
        primes = len(rows[group][1])+zeros[group][1]
        strata.append((all_count, primes, sum(kept), kept[1]))
    return strata


def transfer(trees):
    rows, zeros = panel(16, 530001, 570001)
    for fixed, tree in trees.items():
        key = ''.join(f"{group} {i} {j} {k}\n" for group, leaves in enumerate(tree, 1)
                      for i, j, k in leaves)
        print("Fixed questions, leaf digest", fixed, sha256(key.encode("ascii")).hexdigest())
        transfer_report(apply_groups(rows, zeros, tree))


def run():
    algebra()
    frozen = {}
    for e, low, high in ((8, 220001, 260001), (16, 260001, 320001)):
        rows, zeros = panel(e, low, high)
        data = []
        for group, (negatives, positives) in rows.items():
            pos = list(map(grouped, positives))
            neg = list(map(grouped, negatives))
            audit(pos, neg)
            pc, nc = counts(pos, SIZES), counts(neg, SIZES)
            support(pc)
            data.append(Stratum(pc, nc, len(pos), len(neg), zeros[group][1], zeros[group][0]))
        for fixed in (3, 2, 1):
            solve = partial(optimize, fixed=fixed)
            safe = sum(solve(np.where(s.prime == 0, s.composite, 0))[0] for s in data)
            print("Fixed questions, most safe rejections", fixed, safe)
            for rare in (False, True):
                print("rare, max KL", rare, relative_entropy(data, rare, solve))
                for d in ((65100,) if rare else (65100, 60000)):
                    result, tree = best_ratio(data, rare, 49999, d, solve)
                    print("D, kept primes, continued, ratio, steps", d, result)
                    if fixed == 3 and not graph_bound(data, rare, d, result):
                        print("Break-even certificate", graph_bound(data, rare, d, None))
                    if e == 8 and fixed < 3 and not rare and d == 65100:
                        frozen[fixed] = tree
                        _, _, q, r = map(sum, zip(*apply_groups(rows, zeros, tree)))
                        assert (r, q) == result[:2]
    transfer(frozen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable classifier controls")
    run()
