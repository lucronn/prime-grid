"""Adaptive sign probes with a deterministic policy and exact error counts."""

from fractions import Fraction
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np


def intervals(order, bins):
    """Cuts of cos(pi*j*x) for uniform x=2||t/n||. Use exact midpoint signs."""
    scale = lcm(bins, *(2 * j for j in order))
    points = {i * scale // bins for i in range(bins + 1)}
    for j in order:
        points.update(i * scale // (2 * j) for i in range(1, 2 * j, 2))
    grid = np.array(sorted(points), dtype=np.int64)
    mid = grid[1:] + grid[:-1]
    labels = bins * mid // (2 * scale)
    signs = np.zeros((max(order) + 1, len(mid)), dtype=np.uint8)
    for j in order:
        signs[j] = ((j * mid + scale) // (2 * scale)) % 2
    return scale, np.diff(grid), labels, signs


def insert_bit(word, position, bit):
    low = (1 << position) - 1
    return (word & low) + (bit << position) + ((word & ~low) << 1)


def posterior_policy(prefix, pool, depth, bins, p, lengths, labels, signs):
    """Backward induction. Arrays run over prefix transcripts in parallel."""
    count = len(prefix)
    outcomes = np.arange(1 << count)
    words = sum(signs[j].astype(int) << i for i, j in enumerate(prefix))
    weights = np.array([p**(count-i) * (1-p)**i for i in range(count+1)])
    popcount = np.array([int(v).bit_count() for v in outcomes])
    likelihood = weights[popcount[outcomes[:, None] ^ words]] * (lengths / lengths.sum())
    classes = np.eye(bins)[labels]
    actions = {}
    values = {}
    for subset in combinations(pool, depth):
        noise = np.ones((len(lengths), 1 << depth))
        for pos, j in enumerate(subset):
            response = (np.arange(1 << depth) >> pos) & 1
            noise *= np.where(signs[j, :, None] == response, p, 1-p)
        joint = (noise[:, :, None] * classes[:, None, :]).reshape(len(lengths), -1)
        probs = (likelihood @ joint).reshape(len(outcomes), 1 << depth, bins)
        score = 2 * probs.max(axis=2) - probs.sum(axis=2)
        values[subset] = np.maximum(0, score).T
        actions[subset] = np.where(score > 1e-17, probs.argmax(axis=2), -1).T

    for size in range(depth - 1, -1, -1):
        next_values = {}
        for subset in combinations(pool, size):
            best = np.full((1 << size, len(outcomes)), -1.0)
            choice = np.zeros_like(best, dtype=np.uint8)
            for j in pool:
                if j in subset:
                    continue
                child = tuple(sorted(subset + (j,)))
                pos = child.index(j)
                first = insert_bit(np.arange(1 << size), pos, 0)
                value = values[child][first] + values[child][first + (1 << pos)]
                mask = value > best + 1e-16
                choice[mask] = j
                best[mask] = value[mask]
            actions[subset] = choice
            next_values[subset] = best
        values = next_values

    queries = np.zeros((depth, 1 << (count + depth)), dtype=np.uint8)
    guesses = np.full(1 << (count + depth), -2, dtype=np.int16)

    def compile_paths(subset, observed, suffix, indices):
        size = len(subset)
        addresses = indices + (suffix << count)
        recommended = actions[subset][observed, indices]
        if size == depth:
            guesses[addresses] = recommended
            return
        for j in np.unique(recommended):
            child = tuple(sorted(subset + (int(j),)))
            selection = indices[recommended == j]
            for bit in (0, 1):
                response = insert_bit(observed, child.index(j), bit)
                compile_paths(child, response, suffix + (bit << size), selection)
        # All later outcomes have the same read at this node.
        for later in range(1 << (depth - size)):
            queries[size, addresses + (later << (size + count))] = recommended

    compile_paths((), 0, 0, outcomes)
    assert guesses.min() >= -1
    if depth:
        assert np.isin(queries, pool).all()
        assert (np.diff(np.sort(queries.astype(int), axis=0), axis=0) > 0).all()
        for step, reads in enumerate(queries):
            # The same prefix must issue the same read for every possible future.
            alternatives = reads.reshape(-1, 1 << (count + step))
            assert (alternatives == alternatives[0]).all()
    return queries, guesses, float(values[()][0].sum())


def recount(prefix, queries, guesses, lengths, labels, signs):
    """Count every observation path by error count, using integer widths."""
    count = len(prefix)
    calls = count + len(queries)
    transcripts = np.arange(1 << calls)
    popcount = np.array([i.bit_count() for i in range(1 << count)], dtype=np.int16)
    kept = transcripts % (1 << count)
    totals = [[0] * (calls + 1) for _ in range(3)]
    for atom, width in enumerate(lengths):
        source = sum(int(signs[j, atom]) << pos for pos, j in enumerate(prefix))
        errors = popcount[source ^ kept]
        for pos, j in enumerate(queries):
            errors += signs[j, atom] ^ ((transcripts >> (count + pos)) & 1)
        # 0 is an abstention, 1 is correct and 2 is incorrect.
        category = np.where(guesses < 0, 0, np.where(guesses == labels[atom], 1, 2))
        stats = np.bincount(category*(calls+1) + errors, minlength=3*(calls+1))
        for row, counts in zip(totals, stats.reshape(3, -1)):
            for e, n in enumerate(counts):
                row[e] += int(n) * int(width)
    return totals


def finite_grid_check():
    """Compare a direct modular, flip-by-flip replay with the interval counts."""
    prime, bins = 383, 4
    prefix, pool, depth = (1, 2, 3), (4, 5, 6, 7, 8), 3
    scale, lengths, labels, signs = intervals(prefix + pool, bins)
    queries, guesses, _ = posterior_policy(
        prefix, pool, depth, bins, 0.75, lengths, labels, signs
    )
    endpoints = lengths.cumsum()
    occupancies = np.zeros_like(lengths)
    calls = len(prefix) + depth
    direct = [[0] * (calls+1) for _ in range(3)]
    for root in range(prime):
        distance = min(root, prime - root)
        atom = np.searchsorted(prime * endpoints, 2 * scale * distance)
        occupancies[atom] += 1
        target = 2 * bins * distance // prime
        for flips in range(1 << calls):
            transcript = 0
            for pos in range(calls):
                if pos < len(prefix):
                    j = prefix[pos]
                else:
                    j = int(queries[pos-len(prefix), transcript])
                value = j * root % prime
                negative = int(4 * min(value, prime-value) > prime)
                transcript |= (negative ^ ((flips >> pos) & 1)) << pos
            answer = guesses[transcript]
            category = 0 if answer < 0 else 1 + int(answer != target)
            direct[category][flips.bit_count()] += 1
    assert direct == recount(prefix, queries, guesses, occupancies, labels, signs)


def run(accuracy, calls, bins, adaptive):
    p = Fraction(accuracy, 100)
    depth = 5 if adaptive else 0
    prefix = tuple(range(1, calls - depth + 1))
    pool = tuple(range(calls-depth+1, calls+4)) if adaptive else ()
    scale, lengths, labels, signs = intervals(prefix + pool, bins)
    queries, guesses, estimated = posterior_policy(
        prefix, pool, depth, bins, float(p), lengths, labels, signs
    )
    counts = recount(prefix, queries, guesses, lengths, labels, signs)
    weights = [p**(calls-e) * (1-p)**e / scale for e in range(calls + 1)]
    abstain, correct, wrong = [sum(a*b for a, b in zip(row, weights)) for row in counts]
    assert abstain + correct + wrong == 1
    score = correct - wrong
    assert abs(float(score) - estimated) < 1e-10
    gap = score - Fraction(1, bins)
    first = {}
    if depth:
        for j in pool:
            first[j] = int((queries[0, :1 << len(prefix)] == j).sum())
    return dict(accuracy=accuracy, calls=calls, bins=bins, adaptive=adaptive,
                atoms=len(lengths), first_choices=first, score_exact=str(score),
                coverage=float(correct+wrong), correct=float(correct), wrong=float(wrong),
                precision=float(correct/(correct+wrong)) if correct+wrong else None,
                binary_pass=float((1+score)/2), binary_gap=float(gap/2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    finite_grid_check()
    results = []
    for setting in ((75, 12, 4), (75, 14, 8), (75, 16, 8), (72, 14, 16),
                    (70, 16, 16), (69, 16, 16), (65, 16, 16), (60, 16, 16)):
        for adaptive in (False, True):
            row = run(*setting, adaptive)
            results.append(row)
            print(setting, "adaptive" if adaptive else "static",
                  f"coverage={row['coverage']:.5%} gap={row['binary_gap']:.5%}")
    Path(__file__).with_suffix(".json").write_text(json.dumps(results, indent=2) + "\n")
