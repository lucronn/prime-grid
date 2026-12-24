"""First discovery on disjoint panels and the exact average over all panels."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, sqrt
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_square_lines import strata
from prime_thirteen_four_fresh import prepare
from prime_thirteen_four_fresh_bands import PRIMES, euler


def eligible(z, ranks, sizes):
    """An equal size in two assignment types would merge two complete rank lists."""
    keys = strata(z).astype(np.int64)*(len(z)+1)+sizes
    order = np.argsort(keys, kind="stable")
    cuts = np.flatnonzero(np.diff(keys[order]))+1
    kept = []
    ambiguous = short = 0
    for ids in np.split(order, cuts):
        size = int(sizes[ids[0]])
        assert len(ids) % size == 0 and len(ids) <= 3*size
        if len(ids) != size:
            ambiguous += len(ids)
        elif size < 20:
            short += size
        else:
            ids = ids[ranks[ids].argsort()]
            assert np.array_equal(ranks[ids], np.arange(size))
            kept.append(ids)
    print("Groups, usable, ambiguous rows, short rows", len(cuts)+1, len(kept), ambiguous, short)
    return kept


def freeze(groups, rank):
    rng = np.random.default_rng(20261224681)
    ties = np.random.default_rng(20261224682)
    shuffle = np.random.default_rng(20261224683)
    control = rank.copy()
    panels = []
    for ids in groups:
        control[ids] = shuffle.permutation(rank[ids])
        panels.append(rng.permutation(ids)[:len(ids)//20*20].reshape(-1, 20))
    rows = np.concatenate(panels)
    assert np.unique(rows).size == rows.size

    def pick(scores):
        words = scores[rows].astype(np.int64)
        diff = words[:, :4].sum(axis=1)-words[:, -4:].sum(axis=1)
        return np.where(diff == 0, ties.integers(2, size=len(diff)) == 0, diff < 0)

    left, shuffled = pick(rank), pick(control)
    digest = sha256(rows.astype("<i8"))
    for mask in (left, shuffled):
        digest.update(mask)
    print("Panels, rows, selection digest", len(rows), rows.size, digest.hexdigest(), flush=True)
    assert digest.hexdigest() == "c5ba863e9fd69b1b8bf502a5aa11847ea9cf74819d697da92a36a238cde6b515"
    return rows, left, shuffled


def pivotal(z, hit, rows, left, shuffled):
    labels = hit[rows]
    a, b = labels[:, :16].any(axis=1), labels[:, 4:].any(axis=1)
    key = a ^ b
    assert np.array_equal(key, ~labels[:, 4:16].any(axis=1) &
                          (labels[:, :4].any(axis=1) ^ labels[:, -4:].any(axis=1)))
    chosen = np.where(left, a, b)
    ordered = np.where(left[:, None], labels, labels[:, ::-1])
    position = np.where(ordered.any(axis=1), ordered.argmax(axis=1)+1, 21)
    assert np.array_equal(position <= 16, chosen)
    n = int(key.sum())
    wins = int(chosen[key].sum())
    both = int((a & b).sum())
    assert chosen.sum() == both+wins
    coin = both+n/2
    controls = int(a.sum()), int(np.where(shuffled, a, b).sum())
    print("Both, neither, pivotal, wins, fair, chosen, left, shuffled, oracle",
          both, int((~a & ~b).sum()), n, wins, coin, int(chosen.sum()), *controls, int((a | b).sum()))
    print("First-hit tests through 16, fixed cost", np.minimum(position, 16).sum(), 16*len(rows))
    term = comb(n, wins)
    count = term
    for i in range(wins, n):
        term = term*(n-i)//(i+1)
        count += term
    tail = count/2**n
    p, critical = wins/n, 1.95996398454
    mid = wins+critical**2/2
    half = critical*sqrt(n*p*(1-p)+critical**2/4)
    print("Accuracy, Wilson interval, exact upper tail, relative gain %",
          p, (mid-half)/(n+critical**2), (mid+half)/(n+critical**2), tail, 100*(wins-n/2)/coin)
    block = z[rows] >> 30
    assert np.all(block == block[:, :1])
    heights, region = np.unique(block[key, 0], return_inverse=True)
    trials = np.bincount(region)
    success = np.bincount(region[chosen[key]], minlength=len(heights))
    remaining = (wins-success)/(n-trials)
    print("Blocks, delete-one accuracy range", len(heights), remaining.min(), remaining.max())
    passed = 40*count < 2**n and chosen.sum() > max(controls) and 100*(wins-n/2) > coin
    for parity in (0, 1):
        arm = heights % 2 == parity
        t, w = int(trials[arm].sum()), int(success[arm].sum())
        print("Height parity, trials, wins, rate", parity, t, w, w/t)
        passed &= 2*w > t
    print("Advance", bool(passed))


def stopped(labels, left, shuffled):
    """Interpolate between integer quotas on the empirical first-success curve."""
    def first(rows):
        return np.where(rows.any(axis=1), rows.argmax(axis=1)+1, 21)

    forward = first(labels)
    reverse = first(labels[:, ::-1])
    fair = np.concatenate((forward, reverse))
    best = np.minimum(forward, reverse)
    assert np.array_equal(best <= 16, labels.any(axis=1))

    def price(name, positions):
        n = len(positions)
        cdf = np.bincount(positions, minlength=22).cumsum()
        k = int(np.searchsorted(cdf*2, n))
        assert 1 <= k <= 20 and 2*cdf[k-1] < n <= 2*cdf[k]
        mix = F(int(n-2*cdf[k-1]), int(2*(cdf[k]-cdf[k-1])))
        paid = (int(np.minimum(positions, k-1).sum())+mix*int(n-cdf[k-1]))/n
        direct = (sum(int(n-x) for x in cdf[:k-1])+mix*int(n-cdf[k-1]))/n
        assert direct == paid
        print("Order, cap, last probability, tests per panel at 50%", name, k, mix, float(paid))
        return paid

    base = price("fair", fair)
    paid = price("pattern", np.where(left, forward, reverse))
    price("shuffled", np.where(shuffled, forward, reverse))
    price("left", forward)
    price("right", reverse)
    optimum = price("oracle", best)
    assert optimum <= min(base, paid)
    print("Tests released per panel before selector cost, % saved, speedup",
          float(base-paid), float(100*(1-paid/base)), float(base/paid))


def misses(marks, m, k):
    """Count all m-subsets missing among their first k ordered rows."""
    size, clean, last = len(marks), 0, 0
    first = comb(size-sum(marks), m)
    for j, prime in enumerate(marks):
        after = size-1-j
        if prime:
            first += sum(comb(clean, t)*comb(after, m-1-t) for t in range(k, m))
        else:
            last += comb(clean, k-1)*comb(after, m-k)
            clean += 1
    assert last == first
    return last


def check():
    cases = 0
    for marks in product((0, 1), repeat=7):
        for m in (4, 5, 6):
            for k in range(1, m+1):
                direct = sum(not any(marks[j] for j in panel[:k])
                             for panel in combinations(range(len(marks)), m))
                assert direct == misses(marks, m, k)
                cases += 1
    print("Exhaustive checks", cases)


def average(groups, hit):
    random = ranked = oracle = full = 0
    for ids in groups:
        marks = hit[ids].tolist()
        size = len(ids)
        weight, clean = size//20, size-sum(marks)
        rows = comb(size, 20)
        full += weight
        random += weight*(1-comb(clean, 16)/comb(size, 16))
        ranked += weight*(1-misses(marks, 20, 16)/rows)
        oracle += weight*(1-comb(clean, 20)/rows)
    print("All-panels weighted successes, uniform, sorted, oracle, panels, relative gain %",
          random, ranked, oracle, full, 100*(ranked/random-1))


def run(path):
    check()
    start = process_time()
    with redirect_stdout(None):
        z, rank, sizes = prepare(path, ranks_only=True)
    prepared = process_time()
    groups = eligible(z, rank, sizes)
    rows, left, shuffled = freeze(groups, rank)
    frozen = process_time()
    hit = np.fromiter((euler(v, 4) for v in memoryview(z)), count=len(z), dtype=bool)
    assert sha256(z[hit]).hexdigest() == PRIMES and hit.sum() == 43744
    print("Survivors, proved primes, selected rows' primes", len(z), hit.sum(), hit[rows].sum())
    loaded = process_time()
    pivotal(z, hit, rows, left, shuffled)
    stopped(hit[rows], left, shuffled)
    average(groups, hit)
    print("CPU preparation, freeze, proof recovery, assessment", prepared-start, frozen-prepared,
          loaded-frozen, process_time()-loaded)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable rank and proof checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    run(parser.parse_args().live)
