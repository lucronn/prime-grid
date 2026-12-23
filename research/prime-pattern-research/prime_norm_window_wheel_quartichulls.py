"""Integer certificates for unavoidable errors in global affine presence tests."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
from fractions import Fraction
from itertools import combinations
from math import lcm

import numpy as np
from flint import fmpq_mat

import prime_norm_window_wheel_quartictransfer as transfer


BITS = 24
MASK = (1 << BITS)-1


def cells():
    _, test, _ = transfer.generate()
    flags, _ = transfer.labels(test, "held")
    membership = defaultdict(list)
    for a, group in test:
        for _, v, n, code in group:
            membership[code].append(flags[a, v])
    assert len(membership) == 1213 and sum(flags.values()) == 36 and len(flags) == 1214
    positive = sorted(x for x, labels in membership.items() if any(labels))
    negative = sorted(set(membership)-set(positive))
    print("occupied, empty, duplicate memberships", len(positive), len(negative),
          [labels for labels in membership.values() if len(labels) > 1])
    return positive, negative


def fixed_bits(group):
    mixed = 0
    for x in group[1:]:
        mixed |= group[0]^x
    return MASK^mixed


def priority(group):
    distance = sum((x^y).bit_count() for x, y in combinations(group, 2))
    return fixed_bits(group).bit_count(), -distance, group


def phase_one(matrix, target):
    # The artificial columns give an initial feasible basis with nonnegative RHS.
    rows, cols = matrix.shape
    tab = np.column_stack((matrix, np.eye(rows), target))
    basic = np.arange(cols, cols+rows)
    objective = np.r_[np.zeros(cols), -np.ones(rows)]
    for _ in range(100):
        active = basic >= cols
        if tab[active, -1].sum() < 1e-8:
            return basic
        improve = objective+tab[active, :-1].sum(axis=0)
        improve[basic] = 0.
        enter = improve.argmax()
        if improve[enter] < 1e-9:
            return None
        col = tab[:, enter].copy()
        ratios = np.full(rows, np.inf)
        np.divide(tab[:, -1], col, out=ratios, where=col > 1e-9)
        leave = ratios.argmin()
        if not np.isfinite(ratios[leave]):
            return None
        basic[leave] = enter
        tab[leave] /= col[leave]
        col[leave] = 0.
        tab -= col[:, None]*tab[leave]
    return None


def certificate(group, available):
    fixed = fixed_bits(group)
    eligible = [y for y in available if (y^group[0])&fixed == 0]
    indices = [j for j in range(BITS) if not fixed & (1 << j)]
    if len(eligible) < len(indices)+1:
        return None
    rows = len(indices)+1
    matrix = np.ones((rows, len(eligible)), dtype=np.int64)
    matrix[1:] = (np.array(eligible)[None, :] >> np.array(indices)[:, None]) & 1
    target = [len(group)]+[sum((x >> j)&1 for x in group) for j in indices]
    basis = phase_one(matrix, target)
    if basis is None:
        return None
    extended = np.column_stack((matrix, np.eye(rows, dtype=np.int64)))
    exact = fmpq_mat(extended[:, basis].tolist()).solve(fmpq_mat([[x] for x in target]))
    weights = {}
    for i, column in enumerate(basis):
        value = Fraction(str(exact[i, 0]))
        if not value:
            continue
        if column >= len(eligible) or value < 0:
            return None
        weights[eligible[column]] = value
    denominator = lcm(*(x.denominator for x in weights.values()))
    return denominator, {y: int(value*denominator) for y, value in weights.items()}


def verify(group, denominator, weights):
    if denominator <= 0 or not weights or min(weights.values()) <= 0:
        return False
    if sum(weights.values()) != denominator*len(group):
        return False
    for j in range(BITS):
        mask = 1 << j
        left = denominator*sum(bool(x & mask) for x in group)
        right = sum(w for x, w in weights.items() if x & mask)
        if left != right:
            return False
    return True


def search(positive, negative):
    remaining, empty = set(positive), set(negative)
    records = []
    stats = Counter()
    for width, limit in ((3, 60), (4, 40), (5, 20)):
        while len(remaining) >= width and stats[width] < limit:
            ranked = sorted(combinations(sorted(remaining), width), key=priority)
            for group in ranked:
                if stats[width] >= limit:
                    break
                stats[width] += 1
                witness = certificate(group, sorted(empty))
                if witness:
                    denominator, weights = witness
                    assert verify(group, denominator, weights)
                    assert set(weights) <= empty and set(group) <= remaining
                    remaining.difference_update(group)
                    empty.difference_update(weights)
                    records.append((group, denominator, weights))
                    break
            else:
                break
    print("attempts", dict(stats), "pack", len(records), "remaining", len(remaining), len(empty))
    return records, empty


def check_records(positive, negative, records):
    group_load, empty_load = Counter(), Counter()
    for group, denominator, weights in records:
        assert set(group) <= set(positive) and set(weights) <= set(negative)
        assert verify(group, denominator, weights)
        assert all(prior == group or set(prior).isdisjoint(group) for prior in group_load)
        group_load[group] += 1
        empty_load.update(weights.keys())
        changed = weights.copy()
        first, second = sorted(weights)[:2]
        changed[first] += 1
        changed[second] -= 1
        assert not verify(group, denominator, changed)
    print("supports, denominator bits, load", Counter(len(group) for group, _, _ in records),
          max(d.bit_length() for _, d, _ in records), max(empty_load.values()))
    assert max(empty_load.values()) == 1
    ordered = sorted(group_load.values(), reverse=True)
    print("repeats by occupied group", ordered)
    print("forced false marks by misses", [sum(ordered[m:]) for m in range(len(ordered)+1)])


def extend(records, unused):
    active = [group for group, _, _ in records]
    while active:
        next_pass = []
        for group in active:
            witness = certificate(group, sorted(unused))
            if witness is None:
                continue
            d, weights = witness
            assert verify(group, d, weights) and set(weights) <= unused
            records.append((group, d, weights))
            unused.difference_update(weights)
            next_pass.append(group)
        active = next_pass
    print("extended support", len(records), "remaining empty", len(unused))


def export(records, path):
    lines = ["# Common weight, occupied codes | alternating weight and empty code"]
    for group, d, weights in records:
        left = " ".join(map(str, [d, *group]))
        right = " ".join(f"{w} {x}" for x, w in sorted(weights.items()))
        lines.append(left+" | "+right)
    path.write_text("\n".join(lines)+"\n")


if __name__ == "__main__":
    positive, negative = cells()
    records, unused = search(positive, negative)
    for group, d, weights in records:
        print("witness", group, d, len(weights))
    check_records(positive, negative, records)
    extend(records, unused)
    check_records(positive, negative, records)
    parser = ArgumentParser()
    parser.add_argument("--export", type=Path)
    args = parser.parse_args()
    if args.export:
        export(records, args.export)
