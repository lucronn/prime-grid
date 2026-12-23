"""Rank 13 by 13 squares around complete prime lines on two disjoint panels."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter

import gmpy2
import numpy as np
from flint import ctx, fmpz

from structure import primes_through

WIDTH = 223_092_870
SIZE = 300_000
BANDS = (46, 47)
DRAWS = 19_999
SMALL = primes_through(719)
CUTS = (23, 719)


@dataclass(frozen=True, order=True)
class Line:
    start: int
    step: int

    def centers(self):
        return tuple(self.start + i * self.step for i in range(13))

    def side(self):
        return (c + x for c in self.centers() for x in range(-6, 7) if x)


def columns(k):
    random = Random(130_000 + k)
    result = []
    while len(result) < 64:
        x = random.randrange(7, WIDTH - 6)
        if gcd(x, WIDTH) == 1 and all(abs(x - y) > 12 for y in result):
            result.append(x)
    return sorted(result)


def enumerate_panel(binary, k):
    base = ((1 << k) + WIDTH - 1) // WIDTH * WIDTH
    cols = columns(k)
    assert base + SIZE * WIDTH <= 1 << (k + 1)
    cmd = [binary, *map(str, [SIZE, base, *cols])]
    raw = run(cmd, check=True, timeout=90, stdout=PIPE, text=True)
    lines = []
    for row in raw.stdout.splitlines():
        m, j, c = map(int, row.split())
        assert 0 <= j < j + 12 * m < SIZE and 0 <= c < len(cols)
        lines.append(Line(base + j * WIDTH + cols[c], m * WIDTH))
    assert len(set(lines)) == len(lines)
    lines.sort()
    chosen = {}
    for line in lines:
        chosen.setdefault(line.start % WIDTH, line)
    trials = 64 * sum(SIZE - 12 * m for m in range(1, (SIZE - 1) // 12 + 1))
    print("Band", k, "full rows", base, base + SIZE * WIDTH - 1,
          "trials", trials, "lines", len(lines), "retained", len(chosen))
    print("Window starts and step multiples", [(line.start, line.step // WIDTH)
                                               for line in lines])
    retained = list(chosen.values())
    side = {n for line in retained for n in line.side()}
    assert len(side) == 156 * len(retained)
    assert cols and set(cols).isdisjoint(n % WIDTH for n in side)
    return lines, retained


def eligible(lines, cut):
    start = perf_counter()
    wheel = prod(p for p in SMALL if p <= cut)
    sets = {line: {n for n in line.side() if gcd(n, wheel) == 1} for line in lines}
    ranked = sorted(lines, key=lambda line: (-len(sets[line]), line))
    print("Screen and rank seconds", cut, round(perf_counter() - start, 6))
    for line, sites in sets.items():
        assert sites == {n for n in line.side() if all(n % p for p in SMALL if p <= cut)}
        # When the step preserves every tested residue, whole columns survive or fail.
        if line.step % wheel == 0:
            assert len(sites) % 13 == 0
    return ranked, sets


def checked_prime(n):
    yes = bool(fmpz(n).is_prime())
    assert yes == bool(gmpy2.is_prime(n))
    return yes


def evaluate(lines, retained, orders):
    first = perf_counter()
    centers = {c for line in lines for c in line.centers()}
    assert all(checked_prime(c) for c in centers)
    winning = {line: {n for n in line.side() if checked_prime(n)} for line in lines}
    outcomes = {line: len(winning[line]) for line in retained}
    print("Distinct centers", len(centers), "checked all labels in seconds",
          round(perf_counter() - first, 6))
    if not retained:
        return []
    leader = min(lines, key=lambda line: (-len(winning[line]), line))
    chosen_leader = min(retained, key=lambda line: (-outcomes[line], line))
    print("All leader", leader, 13 + len(winning[leader]),
          "retained leader", chosen_leader, 13 + outcomes[chosen_leader])
    take = (len(retained) + 3) // 4
    total = sum(outcomes.values())
    print("Side primes", total, "quarter size", take,
          "random expectation", take * total / len(retained))
    for cut, (ranked, sites) in orders.items():
        assert all(winning[line] <= sites[line] for line in retained)
        top = ranked[:take]
        hits = sum(outcomes[line] for line in top)
        print(cut, "eligible", sum(map(len, sites.values())),
              "quarter eligible", sum(len(sites[line]) for line in top),
              "hits", hits, "misses", total - hits,
              "recall", hits / total if total else None,
              "first", top[0], "total", 13 + outcomes[top[0]])
    records = [(len(orders[23][1][line]), len(orders[719][1][line]), outcomes[line])
               for line in retained]
    print("Through 23, through 719, observed", records)
    print("Matched strata", sorted(Counter(w for w, s, y in records).items()))
    return records


def score(records, rng):
    groups = defaultdict(list)
    for wheel, score719, outcome in records:
        groups[wheel].append((score719, outcome))
    observed = pairs = 0
    null = np.zeros(DRAWS, dtype=np.int64)
    signs = Counter()
    for wheel, group in sorted(groups.items()):
        if len(group) < 2:
            continue
        ranks, labels = np.array(group).T
        i, j = np.triu_indices(len(group), 1)
        direction = np.sign(ranks[i] - ranks[j])
        observed += int(direction @ np.sign(labels[i] - labels[j]))
        pairs += len(i)
        for (a, b), (c, d) in combinations(group, 2):
            product = (a - c) * (b - d)
            signs[(product > 0) - (product < 0)] += 1
        draws = rng.permuted(np.broadcast_to(labels, (DRAWS, len(group))), axis=1)
        # Only one pair at a time is needed for the conditional permutation sum.
        for left, right, sign in zip(i, j, direction):
            if sign:
                null += sign * np.sign(draws[:, left] - draws[:, right])
    assert signs[1] - signs[-1] == observed and sum(signs.values()) == pairs
    print("Pair scores +1, 0, -1", signs[1], signs[0], signs[-1],
          "sum", observed, "pairs", pairs, "mean", observed / pairs if pairs else None)
    return observed, pairs, null


def test(binary):
    ctx.threads = 1
    assert WIDTH == prod(p for p in SMALL if p <= 23) and SMALL[-1] == 719
    plans = []
    for k in BANDS:
        lines, retained = enumerate_panel(binary, k)
        plans.append((lines, retained, {cut: eligible(retained, cut) for cut in CUTS}))
    print("Choices and rankings fixed for both bands")
    rng = np.random.default_rng(130719)
    scores = []
    for k, plan in zip(BANDS, plans):
        print("Band", k)
        scores.append(score(evaluate(*plan), rng))
    pooled = sum(s for s, n, trials in scores)
    pairs = sum(n for s, n, trials in scores)
    null = sum(trials for s, n, trials in scores)
    upper = int(np.count_nonzero(null >= pooled))
    p = (upper + 1) / (DRAWS + 1)
    print("Pooled", pooled, pairs, pooled / pairs if pairs else None,
          "shuffle exceedances or ties", upper, "p", p)
    print("Pass", all(s > 0 for s, n, trials in scores) and p < 0.05)


def main():
    parser = ArgumentParser()
    parser.add_argument("--pilot", action="store_true", help="synthetic timing only")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "scan"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        if args.pilot:
            run([binary], check=True, timeout=30)
        else:
            test(binary)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
