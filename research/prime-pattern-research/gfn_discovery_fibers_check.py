"""Check a replacement table by streaming the actual five-prime products."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from heapq import merge
from itertools import groupby
from math import isqrt, prod
from operator import itemgetter

import gfn_discovery_parity_grid as grid


def bounds(rows, columns):
    assert grid.LOW == (256*3_256_033_567)**4
    assert grid.HIGH == (256*3_536_515_888)**4
    assert grid.RATIO == 5450 and grid.T == prod(grid.PRIMES[:6])
    assert len(set(grid.VARIABLE)) == 58
    assert all(p > 2**29 and p % 2**19 == 1 for p in grid.VARIABLE)
    x = sorted({r.key for r in rows})
    y = [value for value, _ in reversed(columns)]
    assert len(x) == len(set(y)) == len(y) == 2675 and y == sorted(y)
    for value, triple in columns:
        assert len(set(triple)) == len(triple) == 3
        assert value == prod(grid.VARIABLE[i] for i in triple)
    pairs = Counter()
    for r in rows:
        a, b = r.pair
        assert a < b
        pair = grid.VARIABLE[a]*grid.VARIABLE[b]
        assert r.key == r.d*pair and r.key % 2**19 == r.d
        pairs[pair] += 1
    assert len(pairs) == 703
    lower = 1+(grid.LOW-1)//(max(pairs)*y[-1])
    upper = grid.HIGH//(min(pairs)*y[0])
    assert (lower, upper) == (437, 892)
    assert 2*x[0]*y[0] > grid.HIGH
    max_factor = grid.HIGH//y[0]
    assert max(x[-1], max_factor) < 2**70
    assert grid.HIGH-grid.LOW < 2**158

    def gap(values, offset):
        return min(values[i]-values[i-offset] for i in range(offset, len(values)))

    g1, g2, g10 = gap(x, 1), gap(x, 2), gap(x, 10)
    h1, h100 = gap(y, 1), gap(y, 100)
    assert g1 > 2**31 and g2 > 2**47
    assert g1**3 > 4*max_factor and g2**2 > 2*max_factor
    assert max_factor+max_factor//g10*x[-1] < min(grid.VARIABLE)**3
    assert h100**2 > 2*(grid.HIGH-grid.LOW)
    print("Strip bounds, max rows per pair", lower, upper, max(pairs.values()))
    print("X gaps (1,2,10), Y gaps (1,100)", g1, g2, g10, h1, h100)
    return lower, upper


def products(pair, columns):
    a, b = pair
    factor = grid.VARIABLE[a]*grid.VARIABLE[b]
    for value, triple in reversed(columns):
        if a not in triple and b not in triple:
            yield factor*value, pair


def check(rows, columns, table):
    lower, upper = bounds(rows, columns)
    owners = defaultdict(set)
    for row in rows:
        owners[row.pair].add(row.d)
    # Unique factorization equates products exactly when the five-sets agree.
    streams = (products(pair, columns) for pair in owners)
    events = [0]*(upper+2)
    original, assigned, fresh = Counter(), Counter(), Counter()
    distinct = old_sets = 0
    for value, matches in groupby(merge(*streams), key=itemgetter(0)):
        distinct += 1
        lo = 1+(grid.LOW-1)//value
        hi = min(grid.HIGH//value, isqrt(grid.T//(5450*value)))
        if lo > hi:
            continue
        events[lo] += 1
        events[hi+1] -= 1
        sources = set()
        for _, pair in matches:
            sources.update(owners[pair])
        # A replacement can rescue a cell whose original d missed the strip.
        old = {d for d in sources if lo <= d <= hi}
        new = {table[d] for d in sources if lo <= table[d] <= hi}
        old_sets += bool(old)
        original.update(old)
        assigned.update(new)
        fresh.update(new-old)

    feasible = Counter()
    count = 0
    for e in range(lower, upper+1):
        count += events[e]
        if count and e % 2 == 0 and e % 3:
            feasible[e] = count
    assert count+events[upper+1] == 0
    assert old_sets <= distinct and original.total() == 5_801_814
    assert original+fresh <= feasible and assigned <= feasible
    print("Distinct five-sets, original five-sets, original outputs",
          distinct, old_sets, original.total())
    print("Feasible settings, extremes, total outputs, additional",
          len(feasible), min(feasible), max(feasible), feasible.total(),
          feasible.total()-original.total())
    print("Assigned settings, total outputs, overlap, additional",
          len(set(table.values())), assigned.total(), assigned.total()-fresh.total(),
          fresh.total())
    for label, outside in (("e <= 456", range(lower, 457)), ("e >= 640", range(640, upper+1))):
        print(label, "feasible settings, outputs, assigned settings, outputs",
              len(feasible.keys() & outside), sum(feasible[e] for e in outside),
              len(set(table.values()).intersection(outside)), sum(assigned[e] for e in outside))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable geometry checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("replacements", help="61 comma-separated values in increasing original d order")
    args = parser.parse_args()
    try:
        replacements = [int(s) for s in args.replacements.split(",")]
    except ValueError:
        parser.error("Each replacement must be an integer")
    if len(replacements) != 61 or any(e <= 0 or e % 2 or not e % 3 for e in replacements):
        parser.error("Expected 61 positive even values coprime to 3")
    axis = grid.axis()
    selected = grid.select(axis)
    original_d = sorted({r.d for r in selected})
    assert original_d == [d for d in range(458, 639, 2) if d % 3]
    check(selected, axis, dict(zip(original_d, replacements, strict=True)))
