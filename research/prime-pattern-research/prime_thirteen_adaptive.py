"""Replay two independent sets of neighboring positions at adaptive spacings."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path

from flint import fmpz
import numpy as np

from prime_thirteen_coverage import (ARCHIVE, REPORTS, exact_upper_tail, quarter_law,
                                     read_snapshot, summarize, top_quarter)
from prime_thirteen_coverage_replay import MILLION, STEP, extended_hits, records
from prime_thirteen_exponents import segment


STEPS = range(1, 14)
# m < n share a neighbor iff lcm(m,n) is at most 6m.
PAIRS = [(m, n) for m, n in combinations(STEPS, 2) if n // gcd(m, n) > 6]
RULES = ("uniform", "disjoint pair", "best single", "original", "direct")
SOURCE = 15_113_803


def scores(p, flags, low):
    offsets = p.astype(np.int64) - low
    counts = {}
    for m in STEPS:
        line = np.zeros(len(p), dtype=np.uint8)
        for j in range(1, 7):
            gap = STEP*m*j
            line += flags[offsets-gap] + flags[offsets+gap]
        counts[m] = line
    best = np.zeros(len(p), dtype=np.uint8)
    for m, n in PAIRS:
        np.maximum(best, counts[m]+counts[n], out=best)
    return best, np.maximum.reduce(list(counts.values())), counts


def check(p, score, single):
    """Recompute with exact prime decisions and literal intersections of positions."""
    neighbors = {m: {p+STEP*m*j for j in range(-6, 7) if j} for m in STEPS}
    positions = set.union(*neighbors.values())
    primes = {x for x in positions if fmpz(x).is_prime()}
    pairs = [(m, n) for m, n in combinations(STEPS, 2) if neighbors[m].isdisjoint(neighbors[n])]
    assert pairs == PAIRS and p not in positions and fmpz(p).is_prime()
    matches = {m: len(sites & primes) for m, sites in neighbors.items()}
    value, m, n = max((len((neighbors[m] | neighbors[n]) & primes), m, n) for m, n in pairs)
    assert value == score and single == max(matches.values())
    return (m, matches[m]), (n, matches[n])


def compare(rows, hits, inventory=None):
    history = inventory is None
    bands = range(3, 84) if history else range(333, 450)
    cutoff, deeper = (16, 32) if history else (32, 64)
    reports = np.array([p for p in REPORTS if 3*MILLION <= p < 84*MILLION])
    totals, laws, winning = [], [], []
    shuffled = np.zeros(19_999)
    rng = np.random.default_rng(2026122351)
    histogram = np.zeros(25, dtype=np.int64)
    digest = sha256()
    offers = []
    leading = []
    successes = 0
    eligible = (hits == 0) | (hits > cutoff)
    eligible &= rows["p"] != SOURCE
    # Rebuild both margins of each 10-million segment once.
    pad = 6*max(STEPS)*STEP
    for m in bands:
        if (m-bands.start) % 10 == 0:
            low = m*MILLION-pad
            flags = segment(low, min(m+10, bands.stop)*MILLION+pad)
        a, b = rows["p"].searchsorted([m*MILLION, (m+1)*MILLION])
        ix = a+np.flatnonzero(eligible[a:b])
        block = rows[ix]
        p = block["p"]
        passed = hits[ix] == 0
        targets = np.isin(p, reports) if history else passed
        assert passed[targets].all()
        successes += int(targets.sum())
        best, single, counts = scores(p, flags, low)
        digest.update(best)
        if not history:
            start, stop = inventory.searchsorted([m*MILLION, (m+1)*MILLION])
            listed = inventory[start:stop]
            loc = p.searchsorted(listed)
            assert np.array_equal(p[loc], listed)
            if len(listed):
                leaders = loc[best[loc] == best[loc].max()]
                first = leaders[0]
                offers.append((int(best[first]), int(p[first]), int(single[first]), len(leaders)))
        assert np.array_equal(counts[1], block["single"])
        assert np.array_equal(counts[2], block["double"])
        histogram += np.bincount(best, minlength=25)
        high = int(np.flatnonzero(histogram)[-1])
        if leading and leading[0][1] < high:
            leading.clear()
        for i in np.flatnonzero(best == high):
            leading.append((int(p[i]), high, int(single[i]), int(hits[ix[i]])))
        if history:
            for i in np.flatnonzero(targets):
                check(int(p[i]), int(best[i]), int(single[i]))
                winning.append((int(best[i]), int(p[i])))

        work = (p.astype(float)/MILLION)**2 * np.log2(p.astype(float))
        direct = (passed | (hits[ix] > deeper)).astype(np.uint8)
        costs = np.zeros((len(RULES), 2))
        for residue in (1, 3):
            group = p % 4 == residue
            marked = targets[group]
            policies = [np.full(int(group.sum()), .25)]
            policies.extend(top_quarter(s[group]) for s in (best, single, counts[1], direct))
            for j, weights in enumerate(policies):
                costs[j] += weights[marked].sum(), weights @ work[group]
            if history and marked.any():
                assert marked.sum() == 1
                laws.append(quarter_law(best[group], best[group][marked][0]))
                shuffled += rng.choice(policies[1], size=len(shuffled))
        totals.append(costs)

    print("Historical, candidates, targets", history, histogram.sum(), successes)
    print("Best pair score stream", digest.hexdigest())
    results = summarize(np.array(totals), 2026122352 if history else 2026122353, RULES)
    assert abs(results[0]-successes/4) < 1e-8
    print("Scores, counts", [(i, int(v)) for i, v in enumerate(histogram) if v])
    assert len(leading) == histogram[high]
    for p, score, one, _ in leading:
        lines = check(p, score, one)
        if p == leading[0][0]:
            print("First p, total, lines (multiplier, hits)", p, score, lines)
    if history:
        assert len(winning) == len(laws) == len(reports) == successes
        assert abs(float(sum(v for v, _ in laws))-results[1]) < 1e-9
        print("Exact tail, shuffled reaches", float(exact_upper_tail(laws)),
              int((shuffled >= results[1]-1e-10).sum()), "of", len(shuffled))
        top = max(s for s, _ in winning)
        print("Best reports, strictly ahead, tied", [p for s,p in winning if s == top],
              histogram[top+1:].sum(), histogram[top])
    else:
        available = np.isin([row[0] for row in leading], inventory)
        print("Prize leaders, passed, available", len(leading), sum(k == 0 for *_, k in leading),
              int(available.sum()))
        print("First available maximum", next((row for row, ok in zip(leading, available) if ok), None))
        score, p, single, _ = min(offers, key=lambda row: (-row[0], row[1]))
        ties = sum(size for value, _, _, size in offers if value == score)
        print("Available, tied, first p, score, lines", len(inventory), ties, p, score, check(p, score, single))
        for p, _, _, k in leading:
            if k:
                assert pow(2, p, 2*k*p+1) == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    rows = records(args.folder/"records.bin")
    split = rows["p"].searchsorted(333*MILLION)
    print("Allowed pairs", len(PAIRS))
    compare(rows[:split], rows["k"][:split])
    _, inventory = read_snapshot(args.archive)
    prize = rows[split:]
    compare(prize, extended_hits(prize, args.folder/"more.bin"), inventory)
