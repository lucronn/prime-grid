"""Certify the best recall at any mixture of matched ranking cutoffs."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_early_words import fit, reference, word
from gfn_family_four_yield import REFERENCE, load
from prime_thirteen_four_gaps import gap_scores, half_groups, recover, reduced_panel


TABLE = "94ebd792e3655e9ea3f8f8e2a69ef3531093981d9db4cc60ee521953f5f83a6c"
QUOTA = Fraction(1_548_532, 4_093_353)
RECALL = Fraction(1, 20), QUOTA, Fraction(1, 2), Fraction(99, 100)


def signs(z, n):
    values = np.fromiter((word(x, n) for x in memoryview(z)), dtype="<u2", count=len(z))
    for i in range(0, len(z), 1024):
        assert values[i] == reference(int(z[i]), n)
    return values


def rankings(deep, n, table):
    z = deep[6:-6]
    group, parts, _ = half_groups(z, 20261224400+n)
    scores, _ = gap_scores(deep)
    sizes = np.bincount(group)[group]
    scores["sign"] = -table[signs(z, n)]
    ranks = {}
    for name in ("span", "mirror", "sign"):
        rank = np.empty_like(sizes)
        for part in parts:
            order = part[np.argsort(scores[name][part], kind="stable")]
            rank[order] = np.arange(len(part))
        ranks[name] = rank
        ranks["reverse-"+name] = sizes-1-rank
        print(n, name, "rank digest", sha256(rank).hexdigest())
    return group, sizes, ranks


def panels(source):
    assert len(source) == QUOTA.denominator and source[-1] < 2*int(source[0])
    deep = reduced_panel(source, 2)
    indices = source.searchsorted(deep)
    assert np.array_equal(source[indices], deep)
    train = deep[indices % 2 == 1]
    tests = {2: deep[np.isin(indices % 8, [2, 4, 6])], 4: reduced_panel(source[::8], 4)}
    combined = np.concatenate([train, *tests.values()])
    assert len(np.unique(combined)) == len(combined)
    start = process_time()
    proved = recover(deep, 2)
    print("Power two proof list CPU", process_time()-start)
    start = process_time()
    group, _, _ = half_groups(train, 20261224202)
    table = fit(signs(train, 2), group, np.isin(train, proved, assume_unique=True))
    assert sha256(table).hexdigest() == TABLE
    print("Training rows, CPU", len(train), process_time()-start)
    evaluations, rows = {}, {}
    for n, inputs in tests.items():
        start = process_time()
        group, sizes, ranks = rankings(inputs, n, table)
        print("Ranking CPU", process_time()-start, flush=True)
        if n == 4:
            start = process_time()
            proved = recover(inputs, 4)
            print("Power four proof list CPU", process_time()-start)
        hit = np.isin(inputs[6:-6], proved, assume_unique=True)
        print("Panel, rows, hits, largest stratum", n, len(hit), hit.sum(), sizes.max())
        evaluations[n] = {name: (rank[hit], sizes[hit]) for name, rank in ranks.items()}
        rows[n] = group, sizes, ranks, hit, prefix_price(inputs[6:-6], n)
    evaluations["pool"] = {
        name: tuple(np.concatenate(pair) for pair in zip(evaluations[2][name], evaluations[4][name]))
        for name in evaluations[2]
    }
    return evaluations, rows


def vertices(rank, size):
    """Breakpoints (numerator, denominator, hit numerator) with a common denominator."""
    assert np.all((rank >= 0) & (rank < size))
    pos = np.concatenate(([0], rank, rank+1, [1]))
    den = np.concatenate(([1], size, size, [1]))
    order = np.argsort(pos/den)
    pos, den = pos[order], den[order]
    assert np.all(pos[:-1]*den[1:] <= pos[1:]*den[:-1])
    slopes = np.concatenate(([0], size, -size, [0]))[order].cumsum()
    offsets = np.concatenate(([0], -rank, rank+1, [0]))[order].cumsum()
    hits = slopes*pos + offsets*den
    assert hits[0] == 0 and hits[-1] == len(rank)*den[-1]
    assert np.all(hits[:-1]*den[1:] <= hits[1:]*den[:-1])
    return pos, den, hits


def direct(data, point):
    """Recheck an attaining policy from the individual prime ranks."""
    name, num, den, hits = point
    rank, size = data[name]
    assert int(np.clip(num*size-den*rank, 0, den).sum()) == hits
    return Fraction(num, den), Fraction(hits, den)


def optimum(data, curves, recall):
    first = next(iter(curves))
    count = len(data[first][0])
    target = recall*count
    left, right = (first, 0, 1, 0), (first, 1, 1, count)
    while True:
        # The chord is hits = (a + b*fraction)/scale.
        scale, a, b = chord(left, right)
        best = None
        for name, (num, den, hits) in curves.items():
            limit = int(den.max())*max(scale*count, a+b)
            assert limit < 2**63
            slack = scale*hits - a*den - b*num
            index = int(np.argmax(slack/den))
            gap = Fraction(int(slack[index]), int(den[index]))
            if gap > 0 and (best is None or gap > best[0]):
                best = gap, (name, int(num[index]), int(den[index]), int(hits[index]))
            if gap <= 0:
                assert int(slack.max()) <= 0
        if best is None:
            break
        _, point = best
        if Fraction(point[3], point[2]) < target:
            left = point
        else:
            right = point
    low, below = direct(data, left)
    high, above = direct(data, right)
    weight = (target-below)/(above-below)
    picked = low + (high-low)*weight
    assert 0 <= weight <= 1 and 0 < picked <= recall
    assert picked == (scale*target-a)/b
    return picked, left, right, weight


def prefix_price(z, n):
    low = (z & 127).astype(np.int64)
    dyadic = low & -low
    valuation = np.log2(dyadic).astype(np.int64)
    assert np.all(1 << valuation == dyadic)
    return Fraction(int((n*(2+4*valuation)-1).sum()), 162*n*len(z))


def chord(left, right):
    _, x, d, y = left
    _, u, e, v = right
    scale, a, b = u*d-x*e, y*u-v*x, v*d-y*e
    assert scale > 0 and b > 0 and a >= 0
    return scale, a, b


def price_check(curves, spacing, price):
    """Find the prefix charge needed to make both sign curves redundant."""
    _, left, right, _ = spacing
    scale, a, b = chord(left, right)
    numerator, denominator = 0, 1
    for name in ("sign", "reverse-sign"):
        num, den, hits = curves[name]
        for x, m, y in zip(num.tolist(), den.tolist(), hits.tolist(), strict=True):
            excess = scale*y-a*m-b*x
            remaining = b*(m-x)
            if remaining == 0:
                assert excess <= 0
            elif excess*denominator > numerator*remaining:
                numerator, denominator = excess, remaining
    needed = Fraction(numerator, denominator)
    print("Required and available charge %, covered", float(100*needed), float(100*price), needed <= price)


def transfer(destination, policy):
    group, sizes, ranks, hit, price = destination
    fraction, left, right, weight = policy
    probabilities = np.zeros(len(hit))
    extra = Fraction(0)
    for (name, num, den, _), share in ((left, 1-weight), (right, weight)):
        chances = np.clip(num*sizes-den*ranks[name], 0, den)/den
        probabilities += float(share)*chances
        if "sign" in name:
            extra += share*price*Fraction(den-num, den)
    counts = np.bincount(group)
    good = np.bincount(group, weights=hit)
    means = np.bincount(group, weights=probabilities)/counts
    assert np.allclose(means, float(fraction), rtol=0, atol=1e-11)
    centered = np.bincount(group, weights=(probabilities-means[group])**2)
    variance = np.sum(good*(counts-good)*centered/(counts*np.maximum(1, counts-1)))
    found = probabilities[hit].sum()
    expected = hit.sum()*float(fraction)
    assert np.isclose(good@means, expected) and variance > 0
    saved = 1-hit.sum()*float(fraction+extra)/found
    print("Transfer hits, expected, SD, deviation, free saving %, charged saving %",
          found, expected, np.sqrt(variance), (found-expected)/np.sqrt(variance),
          100*(1-expected/found), 100*saved)


def controls():
    sizes = np.array([2, 3, 3, 5], dtype=np.int64)
    policies = {"first": (np.array([0, 1, 2, 4]), sizes),
                "second": (np.array([1, 0, 1, 2]), sizes)}
    curves = {name: vertices(*pair) for name, pair in policies.items()}
    points = set()
    for ranks, widths in policies.values():
        for width in widths.tolist():
            for num in range(width+1):
                q = Fraction(num, width)
                hits = sum(min(1, max(0, q*int(m)-int(r))) for m, r in zip(widths, ranks))
                points.add((q, hits))
    for recall in RECALL + (Fraction(1, 4), Fraction(3, 4)):
        target = recall*len(sizes)
        best = min(x+(u-x)*(target-y)/(v-y) for (x, y), (u, v) in product(points, repeat=2)
                   if y <= target <= v and y < v)
        assert best == optimum(policies, curves, recall)[0]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Sorted 40-bit survivor inventory")
    args = parser.parse_args()
    controls()
    source = load(args.live, "<u8", REFERENCE[40][2])
    evaluations, rows = panels(source)
    for label, data in evaluations.items():
        curves = {name: vertices(*pair) for name, pair in data.items()}
        geometry = {name: curve for name, curve in curves.items() if "sign" not in name}
        for family, allowed in (("spacing", geometry), ("all", curves)):
            for recall in RECALL:
                solution = optimum(data, allowed, recall)
                picks, left, right, weight = solution
                print(label, family, recall, "selected %, saved %, left, right, right weight",
                      f"{100*float(picks):.8f}", f"{100*float(1-picks/recall):.8f}",
                      left, right, f"{float(weight):.9f}")
                if recall == QUOTA:
                    if family == "spacing":
                        price = rows[label][-1] if label in rows else min(row[-1] for row in rows.values())
                        price_check(curves, solution, price)
                    if label in rows:
                        transfer(rows[6-label], solution)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable certificate checks")
    main()
