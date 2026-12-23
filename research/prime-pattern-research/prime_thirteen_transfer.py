"""Transfer the predeclared density comparison to the ordinary 30,030 grid."""

from collections import defaultdict
from fractions import Fraction
from math import gcd
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

import prime_thirteen as grid
import prime_thirteen_holdout as trial
import prime_thirteen_holdout_check as replay


def center_columns():
    columns = []
    for col in range(7, grid.GAP-6):
        if gcd(col, grid.GAP) == 1 and (not columns or col-columns[-1] >= 7):
            columns.append(col)
    return set(columns)


def panel(binary, k, columns):
    left, right = k*grid.SIZE+1, (k+1)*grid.SIZE
    found, _, exceptional = grid.find(binary, left, right)
    assert not exceptional
    occupied = {}
    for start, step in sorted(found):
        col = start % grid.GAP
        if col in columns and left+6 <= start and start+12*step+6 <= right:
            occupied.setdefault(col, trial.Line(start, step))
    used = set()
    lines = []
    for line in sorted(occupied.values()):
        sites = set(line.side())
        if used.isdisjoint(sites):
            used.update(sites)
            lines.append(line)
    assert len(used) == 156*len(lines)
    assert columns.isdisjoint(v%grid.GAP for v in used)
    print("Panel, occupied, disjoint, first and last step multiple", k, len(occupied),
          len(lines), min(r.step for r in lines)//grid.GAP, max(r.step for r in lines)//grid.GAP)
    return lines, {cut: trial.eligible(lines, cut) for cut in trial.CUTS}


def verify(k, lines, orders, records, groups):
    for line, record in zip(lines, records, strict=True):
        assert all(map(replay.prime, line.centers()))
        neighbors = [p+x for p in line.centers() for x in (-6, -4, -2, 2, 4, 6)]
        eligible = [sum(all(n % q for q in trial.SMALL if q <= cut) for n in neighbors)
                    for cut in trial.CUTS]
        assert (*eligible, sum(map(replay.prime, neighbors))) == record
        groups[k, record[0]].append(record[1:])

    take = (len(lines)+3)//4
    hits = dict(zip(lines, (r[-1] for r in records), strict=True))
    lists = []
    costs = []
    wins = []
    for column, cut in enumerate(trial.CUTS):
        top = sorted(range(len(lines)), key=lambda i: (-records[i][column], lines[i]))[:take]
        winners = [lines[i] for i in top]
        assert winners == orders[cut][0][:take]
        lists.append(set(winners))
        costs.append(sum(len(orders[719][1][line]) for line in winners))
        wins.append(sum(hits[line] for line in winners))
    budget = min(costs)
    expected = [Fraction(budget*w, c) for w, c in zip(wins, costs, strict=True)]
    print("Shortlist overlap, costs, wins, equal budget, expected and difference",
          len(lists[0] & lists[1]), costs, wins, budget, expected, float(expected[1]-expected[0]))
    leader = min(lines, key=lambda x: (-hits[x], x))
    print("Leader, primes, step multiple", leader, 13+hits[leader], leader.step//grid.GAP)


def main():
    trial.ctx.threads = 1
    columns = center_columns()
    print("Eligible center columns", len(columns))
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"lines"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             Path(grid.__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        panels = {k: panel(binary, k, columns) for k in (5, 6)}
    groups = defaultdict(list)
    rng = np.random.default_rng(130719)
    results = []
    for k, (lines, orders) in panels.items():
        records = trial.evaluate(lines, lines, orders)
        verify(k, lines, orders, records, groups)
        results.append(trial.score(records, rng))
    total = sum(score for score, _, _ in results)
    assert total == sum(replay.score(group) for group in groups.values())
    draws = sum(null for _, _, null in results)
    print("Pooled score, pairs, shuffle p", total, sum(n for _, n, _ in results),
          (1+int(np.count_nonzero(draws >= total)))/(trial.DRAWS+1))
    replay.exact({key: group for key, group in groups.items() if len(group) > 1})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable transfer checks")
    main()
