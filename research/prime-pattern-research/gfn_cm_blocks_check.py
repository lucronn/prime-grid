"""Fixed-rate replay using every binary cut of one whole sign group."""

from itertools import combinations, product
from math import gcd

import numpy as np

from gfn_cm_trees import panel


def partitions(rows):
    bits = [sum(((r >> j) & 1) << i for i, r in enumerate(rows)) for j in range(48)]
    full = (1 << len(rows))-1
    used = set()
    groups = []
    for axis in (0, 1):
        for j in range(3):
            i = 12*axis+2*j
            a, b = bits[i], bits[i+1]
            assert a ^ b == bits[24+4*j+axis]
            groups.append((a & b, a & ~b, b & ~a, full ^ (a | b)))
            used.update((i, i+1, 24+4*j+axis))
    groups.extend((a, full ^ a) for i, a in enumerate(bits) if i not in used)
    assert len(groups) == 36
    return groups


def overlap(groups, prime):
    missing = affected = worst = total = 0
    for triple in combinations(groups, 3):
        holes = 0
        for a, b, c in product(*triple):
            total += 1
            if not (a & b & c & prime):
                holes += 1
        if not holes:
            continue
        affected += 1
        missing += holes
        worst = max(worst, holes)
        for axis in range(3):
            a, b, c = triple[axis:]+triple[:axis]
            supports = [{k for k, mask in enumerate(c) if x & y & mask & prime}
                        for x, y in product(a, b)]
            assert all(supports)
            assert all(left & right for left, right in combinations(supports, 2))
    assert total == 89920
    print("Support cells, missing, affected, largest hole count", total, missing, affected, worst)


def cut_counts(groups, prime):
    # Each adaptive third answer can accept any subset of its levels.
    # Enumerate one member of each complementary pair, including reject-all.
    cuts = [0]
    for levels in groups:
        subsets = [0]
        for value in levels[:-1]:
            subsets += [mask | value for mask in subsets]
        cuts.extend(subsets[1:])
    assert len(cuts) == 73
    pairs = []
    for left, right in combinations(groups, 2):
        pairs.extend(a & b for a, b in product(left, right))

    def counts(restrict):
        return np.array([[(branch & cut).bit_count() for cut in cuts]+[branch.bit_count()]
                         for branch in (p & restrict for p in pairs)], dtype=np.int64)

    return counts(prime), counts(-1)


def maxima(groups, fixed_scores, adaptive_scores):
    roots = [[0]*len(levels) for levels in groups]
    best_fixed = offset = 0
    for i, j in combinations(range(len(groups)), 2):
        left, right = len(groups[i]), len(groups[j])
        end = offset+left*right
        best_fixed = max(best_fixed, sum(fixed_scores[offset:end]))
        for x in range(left):
            value = sum(adaptive_scores[offset+x*right:offset+(x+1)*right])
            roots[i][x] = max(roots[i][x], value)
        for y in range(right):
            value = sum(adaptive_scores[offset+y:end:right])
            roots[j][y] = max(roots[j][y], value)
        offset = end
    assert offset == len(fixed_scores) == len(adaptive_scores)
    return best_fixed, max(map(sum, roots))


def check(e, low, high, expected, references):
    data, forced = panel(e, low, high)
    size = sum(len(neg)+len(pos)+sum(forced[k]) for k, (neg, pos) in data.items())
    positives = sum(len(pos)+forced[k][1] for k, (_, pos) in data.items())
    assert (size, positives) == expected
    c, d = 49999, 65100
    scores = [0, 0]
    for k, (neg, pos) in data.items():
        groups = partitions(pos+neg)
        prime = (1 << len(pos))-1
        overlap(groups, prime)
        pc, nc = cut_counts(groups, prime)
        leaves = []
        for index, (hits, count) in enumerate(references):
            reward, tax = c*size+d*count, d*hits
            # Any change in hit count at the same score must exceed the panel size in primes.
            assert tax//gcd(reward, tax) > positives
            scores[index] += reward*forced[k][1]-tax*sum(forced[k])
            values = reward*pc-tax*nc
            cut = values[:, :-1]
            leaves.append(np.maximum(cut.max(axis=1), values[:, -1]-cut.min(axis=1)).tolist())
        for index, value in enumerate(maxima(groups, *leaves)):
            scores[index] += value
    for score, (hits, count) in zip(scores, references, strict=True):
        assert score == hits*c*size
        print("Maximum, retained, continued", score, hits, count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable support and rate checks")
    check(8, 220001, 260001, (2795, 472), ((416, 1622), (414, 1523)))
    check(16, 260001, 320001, (7389, 615), ((526, 4233), (526, 4106)))
