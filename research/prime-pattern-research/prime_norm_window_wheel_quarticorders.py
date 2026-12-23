"""Exact within-exponent obstructions and a retrospective interpolation control."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, lcm
from random import Random

import numpy as np
from flint import fmpq_mat, nmod_mat

import prime_norm_window_wheel_quartichulls_check as independent
from prime_norm_window_wheel_quartichulls import phase_one, transfer


def labels():
    training, held, _ = transfer.generate()
    flags, _ = transfer.labels(held, "held")
    alternate = independent.census()
    seen = set()
    rng = Random(transfer.SEED)
    for a, items in training+held:
        # Replay the frozen permutation from the sorted multipliers.
        order = sorted(v for _, v, _, _ in items)
        for i in range(len(order)-1, 0, -1):
            j = rng.randrange(i+1)
            order[i], order[j] = order[j], order[i]
        assert order == [v for _, v, _, _ in items]
        if a < transfer.SPLIT:
            continue
        for _, v, n, code in items:
            assert code == independent.signature(a, n)
            assert flags[a, v] == alternate[code]
            seen.add(code)
    assert seen == set(alternate) and sum(flags.values()) == 36
    groups = []
    for a, items in held:
        codes = [record[-1] for record in items]
        primes = [i for i, (_, v, _, _) in enumerate(items) if flags[a, v]]
        if primes:
            groups.append((a, codes, primes))
    print("prime counts", Counter(len(primes) for _, _, primes in groups),
          "eligible", len(groups), "positions", sum(len(codes) for _, codes, _ in groups))
    return groups


def digits(code):
    return [(code >> bit)&1 for bit in range(24)]


def differences(groups):
    exponents, rows, strict = [], [], []
    for a, codes, primes in groups:
        if len(primes) != 1:
            continue
        winner = primes[0]
        target = digits(codes[winner])
        for j, other in enumerate(codes):
            if j == winner:
                continue
            rows.append([x-y for x, y in zip(target, digits(other))])
            exponents.append(a)
            strict.append(j < winner)
    return exponents, rows, strict


def contradiction(rows, strict, indices):
    # Translate every comparison by one, then normalize the sum of coefficients to one.
    matrix = np.array([rows[i]+[0] for i in indices], dtype=np.int64).T+1
    target = [1]*len(matrix)
    basis = phase_one(matrix, target)
    if basis is None:
        return None
    extended = np.column_stack((matrix, np.eye(len(matrix), dtype=np.int64)))
    solution = fmpq_mat(extended[:, basis].tolist()).solve(fmpq_mat([[1]]*len(matrix)))
    weights = {}
    for pos, column in enumerate(basis):
        value = Fraction(str(solution[pos, 0]))
        if not value:
            continue
        if value < 0 or column >= len(indices):
            return None
        weights[indices[column]] = value
    if not any(strict[i] for i in weights):
        return None
    common = lcm(*(x.denominator for x in weights.values()))
    return {i: int(x*common) for i, x in weights.items()}


def check(rows, strict, weights):
    return (all(x > 0 for x in weights.values())
            and any(strict[i] for i in weights)
            and all(sum(x*rows[i][j] for i, x in weights.items()) == 0
                    for j in range(len(rows[0]))))


def upper_bound(groups, depth=3, limit=256):
    exponents, rows, strict = differences(groups)
    single = sorted(set(exponents))
    print("one-prime exponents, comparisons and strict", len(single), len(rows), sum(strict))
    assert not check([[1], [-1]], [False, False], {0: 1, 1: 1})
    assert check([[1], [-1]], [False, True], {0: 1, 1: 1})
    supports, relations = [], []
    attempted = 0
    for skipped in range(depth+1):
        for missed in combinations(single, skipped):
            if any(group.isdisjoint(missed) for group in supports):
                continue
            if attempted >= limit:
                print("proposal limit", attempted)
                return skipped
            allowed = [i for i, a in enumerate(exponents) if a not in missed]
            witness = contradiction(rows, strict, allowed)
            attempted += 1
            if not witness:
                print("no certificate on this proposal", missed)
                return skipped
            assert check(rows, strict, witness)
            wrong = witness.copy()
            wrong[next(iter(wrong))] += 1
            assert not check(rows, strict, wrong)
            supports.append(frozenset(exponents[i] for i in witness))
            relations.append(witness)
        print("omissions, covered, cumulative certificates", skipped, comb(len(single), skipped),
              len(relations))

    # Recheck coverage using bit masks independently of the set-based search.
    masks = [sum(1 << single.index(a) for a in group) for group in supports]
    for missed in combinations(range(len(single)), depth):
        bits = sum(1 << i for i in missed)
        assert any(not bits & mask for mask in masks)
    print("exponent support sizes", Counter(map(len, supports)),
          "largest weight bits", max(x.bit_length() for row in relations for x in row.values()))
    return depth+1


def features(code, signed):
    if signed:
        row = list(independent.vector(code)[1:])
    else:
        row = digits(code)
    return row+[x*y for x, y in combinations(row, 2)]


def contrast(groups, signed):
    rows, targets = [], []
    for _, codes, primes in groups:
        negative = next((i for i in range(len(codes)) if i not in primes), 0)
        matrix = [features(x, signed) for x in codes]
        for j in range(1, len(codes)):
            rows.append([x-y for x, y in zip(matrix[j], matrix[0])])
            targets.append([int(j == t)-int(0 == t) for t in (primes[0], negative)])
    return np.array(rows, dtype=np.int64), np.array(targets, dtype=np.int64)


def modular_rank(matrix, modulus):
    values = matrix % modulus
    rank = 0
    for col in range(values.shape[1]):
        available = np.flatnonzero(values[rank:, col])
        if not len(available):
            continue
        pivot = rank+available[0]
        values[[rank, pivot]] = values[[pivot, rank]]
        pivot_row = values[rank, col:]*pow(int(values[rank, col]), -1, modulus) % modulus
        rest = values[rank+1:, col:]
        rest[:] = (rest-rest[:, :1]*pivot_row) % modulus
        rank += 1
        if rank == len(values):
            break
    return rank


def interpolate(groups):
    binary, y = contrast(groups, False)
    signed, _ = contrast(groups, True)
    rank = nmod_mat((signed % 65537).tolist(), 65537).rank()
    other = modular_rank(binary, 1009)
    print("difference shape, modular ranks", binary.shape, rank, other)
    if min(rank, other) < len(y):
        return
    coefficients = np.linalg.lstsq(binary, y, rcond=None)[0]
    weights = np.rint(coefficients*1000000).astype(np.int64)
    assert int(np.abs(weights).max())*600 < 2**63
    print("max weight, target deviations", abs(weights).max(),
          abs(binary@weights-1000000*y).max(axis=0).tolist())
    for column in (0, 1):
        hits, margins = 0, []
        for _, codes, primes in groups:
            scores = [sum(int(w)*x for w, x in zip(weights[:, column], features(code, False)))
                      for code in codes]
            chosen = max(range(len(codes)), key=scores.__getitem__)
            hits += chosen in primes
            assert chosen in primes if not column else (chosen not in primes or len(primes) == len(codes))
            margins.append(max(scores)-sorted(scores)[-2])
        assert min(margins) > 0
        print("control, hits, minimum exact margin", column, hits, min(margins))


if __name__ == "__main__":
    groups = labels()
    forced = upper_bound(groups)
    print("forced single misses, upper hits among 192", forced, len(groups)-forced)
    interpolate(groups)
