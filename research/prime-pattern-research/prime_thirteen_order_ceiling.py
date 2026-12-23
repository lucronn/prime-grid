"""A uniform ceiling on pass yield for a common ordering of the 13-row masks."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np

from prime_thirteen_coverage_masks import FIRST, LAST, MASK_COUNT, checked_masks
from prime_thirteen_coverage_replay import MILLION, records, extended_hits


def certificate(sizes, failures, fraction=Fraction(1, 4)):
    """Exact minimum of failures·x at the common fractional quota, 0<=x<=1."""
    # Find a breakpoint by bisection on distinct ratios. Only the exact
    # integer comparisons and the matching primal and dual values certify it.
    active = np.flatnonzero(sizes)
    n = int(sizes.sum())
    assert 0 < n < 100_000 and 0 <= failures.min() and failures.max() < 3_000_000
    assert 0 < fraction <= 1
    quota = fraction * n
    while active.size:
        ratios = failures[active]/sizes[active]
        mid = active.size // 2
        pivot = active[np.argpartition(ratios, mid)[mid]]
        a, b = int(failures[pivot]), int(sizes[pivot])
        cost = b*failures - a*sizes
        below = cost < 0
        left = quota - int(sizes[below].sum())
        if left < 0:
            active = active[cost[active] < 0]
        elif left > int(sizes[cost == 0].sum()):
            active = active[cost[active] > 0]
        else:
            primal = int(failures[below].sum()) + left*a/b
            dual = (a*quota + int(np.minimum(cost, 0).sum())) / b
            assert primal == dual
            return dual, Fraction(a, b)
    raise AssertionError("No marginal mask")


def tiny():
    """All weak rankings and all pairs of nonempty binary-size populations."""
    rankings = [s for s in product(range(3), repeat=3) if set(s) == set(range(max(s)+1))]
    groups = []
    for flags in product(range(3), repeat=3):
        if any(flags):
            groups.append((tuple(int(t > 0) for t in flags), tuple(int(t == 2) for t in flags)))
    groups.extend([((2, 0, 1), (1, 0, 1)), ((1, 2, 2), (0, 1, 0))])

    def weights(size, score):
        # Include even absent masks using each group's score threshold.
        for level in range(max(score), -1, -1):
            above = sum(n for n, s in zip(size, score) if s > level)
            tied = sum(n for n, s in zip(size, score) if s == level)
            budget = sum(size) - 4*above
            if 0 < budget <= 4*tied:
                return [Fraction(budget, 4*tied) if s == level else int(s > level) for s in score]
        raise AssertionError("No cutoff")

    tested = sharp = 0
    for pair in product(groups, repeat=2):
        combined = np.sum([d for _, d in pair], axis=0)
        bound = min(certificate(np.array(n), combined)[0] for n, _ in pair)
        for score in rankings:
            x, y = (weights(n, score) for n, _ in pair)
            assert all(a <= b for a, b in zip(x, y)) or all(a >= b for a, b in zip(x, y))
            actual = sum(a*d for v, (_, costs) in zip((x, y), pair) for a, d in zip(v, costs))
            assert actual >= bound
            tested += 1
            sharp += actual == bound
    print("All tiny rankings, bound attained", tested, sharp)


def limits(sizes, failed, feasible, yields, ceiling):
    """Find the first certified grid point. Check its immediate predecessor too."""
    total = int(sizes.sum())
    combined = failed.sum(axis=1)
    for r, residue in enumerate((1, 3)):
        clear = (combined[r] == 0) & (sizes[r].sum(axis=0) > 0)
        common = clear & (sizes[r].min(axis=0) > 0)
        counts = sizes[r][:, clear].sum(axis=1)
        print("Residue, masks with no failure, common, smallest union size",
              residue, int(clear.sum()), int(common.sum()), int(counts.min()))

    def margin(tick):
        fraction = Fraction(tick, 10_000)
        floor = sum(min(certificate(group, cost, fraction)[0] for group in groups)
                    for groups, cost in zip(sizes, combined, strict=True))
        return fraction*yields[64] - (fraction*total - floor)

    above = 2500
    assert feasible >= Fraction(1, 4) and margin(above) == yields[64]/4-ceiling > 0
    below = 0
    while above - below > 1:
        tick = (above + below)//2
        if margin(tick) > 0:
            above = tick
        else:
            below = tick
    assert below > 0 and margin(below) <= 0 < margin(above)
    print("Direct64 grid, adjacent margins and largest fraction",
          below, float(margin(below)), above, float(margin(above)), feasible, float(feasible))
    assert all(yields[k] <= yields[k+1] for k in range(32, 64))
    first = next(k for k in range(32, 65) if yields[k]/4 > ceiling)
    print("First depth, prior and current direct passes, margin", first, float(yields[first-1]/4),
          float(yields[first]/4), float(yields[first]/4-ceiling))


def evaluate(folder):
    archive = records(folder/"records.bin")
    block = archive[archive["p"].searchsorted(FIRST*MILLION):]
    first = extended_hits(block, folder/"more.bin")
    sizes = np.zeros((2, LAST-391, MASK_COUNT), dtype=np.int64)
    failed = np.zeros_like(sizes)
    yields = {k: Fraction() for k in range(32, 65)}
    feasible = Fraction(1)
    for m in range(391, LAST):
        low, high = m*MILLION, (m+1)*MILLION
        raw, masks = checked_masks(block, low, high)
        start = block["p"].searchsorted(low)
        hits = first[start:start+len(raw)]
        for r, residue in enumerate((1, 3)):
            group = (raw["p"] % 4 == residue) & (raw["k"] == 0)
            sizes[r, m-391] = np.bincount(masks[group], minlength=MASK_COUNT)
            failed[r, m-391] = np.bincount(masks[group & (hits > 0)], minlength=MASK_COUNT)
            n = int(group.sum())
            counts = np.bincount(hits[group], minlength=129)
            passed = int(counts[0])
            deep = n
            for k in yields:
                deep -= int(counts[k])
                yields[k] += Fraction(n*passed, deep)
            feasible = min(feasible, Fraction(deep, n))
    assert sizes.sum() == 2_566_635 and np.all(failed <= sizes)
    quota = Fraction(int(sizes.sum()), 4)
    uniform = quota - Fraction(int(failed.sum()), 4)
    direct = yields[64]/4
    assert uniform == yields[32]/4
    lower = Fraction()
    for r, residue in enumerate((1, 3)):
        costs = failed[r].sum(axis=0)
        options = []
        for m, weights in enumerate(sizes[r], 391):
            minimum, price = certificate(weights, costs)
            options.append((minimum, m, price))
        minimum, block_id, price = min(options)
        print("Residue, minimum expected failures, million, dual price", residue, minimum, block_id, price)
        lower += minimum
    ceiling = quota-lower
    print("Quota, uniform, maximum pass bound, direct", float(quota), float(uniform), float(ceiling), float(direct))
    print("Direct margin, relative margin over ceiling", float(direct-ceiling), float(direct/ceiling-1))
    print("Uniform failures fraction left at minimum", float(lower/(quota-uniform)))
    limits(sizes, failed, feasible, yields, ceiling)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all exact checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    tiny()
    evaluate(parser.parse_args().coverage)
