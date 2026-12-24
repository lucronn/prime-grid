"""Exact optimum over disjoint reports with independent false alarms and full recall."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

from flint import arb, ctx

from prime_thirteen_four_bins import M, RATES, ball, perfect, verified


def score(hist, p, f, k):
    """Compress c equal-size affine recurrences with a truncated shift polynomial."""
    q = 1-p
    hit = [1-q**j for j in range(k+1)]
    value = [0]*(k+1)
    for m, c in sorted(hist.items(), reverse=True):
        clear = q**m
        a, b = clear*(1-f), clear*f
        # T shifts a budget by m on a false alert. For this entire size
        # use T**c for continuation and 1+T+...+T**(c-1) for immediate hits.
        updated = [0]*(k+1)
        prefix = 0
        for d in range((k-1)//m+1):
            term = comb(c, d)*a**(c-d)*b**d if d <= c else 0
            prefix = (int(d == 0)-term+b*prefix)/(1-a)
            for j in range(1, k-d*m+1):
                updated[j+d*m] += term*value[j]+prefix*hit[min(m, j)]
        value = updated
    return value[k]


def brute(sizes, p, f):
    """Enumerate every true set, report vector and possible all-miss list."""
    n = sum(sizes)
    groups = [i for i, m in enumerate(sizes) for _ in range(m)]
    entries = {}
    for state in product((0, 1), repeat=n):
        active = {i for i, bit in zip(groups, state, strict=True) if bit}
        prior = p**sum(state)*(1-p)**(n-sum(state))
        for flags in product((0, 1), repeat=len(sizes)):
            if any(not flags[i] for i in active):
                continue
            mass = prior*prod(f if bit else 1-f for i, bit in enumerate(flags) if i not in active)
            entries.setdefault(flags, []).append((state, mass))
    assert sum(mass for rows in entries.values() for _, mass in rows) == 1
    for k in range(1, n+1):
        lists = list(combinations(range(n), k))
        yield sum(max(sum(w for state, w in rows if any(state[j] for j in jobs))
                      for jobs in lists) for rows in entries.values())


def small():
    count = 0
    for sizes in [(2, 3), (3, 1, 2), (1, 1, 3), (2, 2, 2), (1, 2, 2, 1)]:
        for p, f in product([F(1, 17), F(1, 3)], [F(0), F(1, 7), F(1, 2), F(1)]):
            for k, best in enumerate(brute(sizes, p, f), 1):
                result = score(Counter(sizes), p, f, k)
                assert best == result
                assert result >= score({sum(sizes): 1}, p, f, k)
                assert result <= score({1: sum(sizes)}, p, f, k)
                count += 1
    print("Exact label, report and all-list controls", count)


def boundary(hist, p, k):
    """First failing integer in trillionths, checked on both sides using Arb."""
    scale = 10**12
    if score(hist, p, arb(0), k) < .5:
        return None
    lower, upper = 0, 10**8
    while upper-lower > 1:
        middle = (lower+upper)//2
        if score(hist, p, arb(middle)/scale, k) > .5:
            lower = middle
        else:
            upper = middle
    assert score(hist, p, arb(lower)/scale, k) > .5
    assert score(hist, p, arb(upper)/scale, k) < .5
    return lower


def run(path):
    small()
    data = verified(path, False)
    for rate, prob in RATES.items():
        p = ball(prob)
        for k in (12, 14, 18):
            blocks, remainder = divmod(M, k)
            control = {k: blocks}
            if remainder:
                control[remainder] = 1
            menus = {"single": {1: M}, "blocks": control,
                     **{name: data[name] for name in ("oriented5", "square5", "oriented6", "square6")}}
            best = None
            for name, hist in menus.items():
                ideal = score(hist, p, arb(0), k)
                assert ideal.overlaps(perfect(hist, p, k))
                one = score(hist, p, arb(1)/10**6, k)
                if name == "single":
                    best = one
                else:
                    assert one < best
                if name == "single" or k == 18:
                    print(rate, k, name, "perfect, 1 ppm, last passing ppt",
                          round(float(ideal), 10), round(float(one), 10), boundary(hist, p, k))
            # Additional necessary bound even if infinitely many fresh rows are offered.
            limit = 1-(((1-p)/20)/(p+(1-p)/20))**k
            finite = score({1: M}, p, arb(1)/20, k)
            assert finite.overlaps(limit) or finite < limit
            print(rate, k, "5% false optimum and infinite bound", float(finite), float(limit))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the posterior and finite checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    args = parser.parse_args()
    with ctx.workprec(512):
        run(args.live)
