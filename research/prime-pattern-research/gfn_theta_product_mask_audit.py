"""Audit low-rank parity masks, coverage, extraction, and annual error charges."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import exp, gcd


LOW, HIGH = 2_468_413_344, 2_911_999_968
COUNT = 7_342_047
LIMIT = 1 << 22


def axes(start, end):
    values = [v for v in range(start, end+1) if gcd(v, 6) == 1]
    classes = defaultdict(list)
    for value in values:
        reduced = value
        for p in range(5, 253, 2):
            while reduced % (p*p) == 0:
                reduced //= p*p
        classes[reduced].append(value)
    return values, classes


def incidence():
    xs, xk = axes(52_450, 63_550)
    ys, yk = axes(41_810, 50_590)
    degrees = Counter()
    active_x, active_y = {}, {}
    squares = set()
    for k in xk.keys() & yk.keys():
        for x, y in product(xk[k], yk[k]):
            if LOW <= x*y <= HIGH:
                squares.add(x*y)
                active_x[x] = active_y[y] = k
                degrees[x] += 1
                degrees[y] += 1
    assert len(squares) == 70 and sum(degrees.values()) == 156
    assert len(active_x) == len(active_y) == 43 and len(set(active_x.values())) == 31
    for active, cap in [(active_x, 2), (active_y, 3)]:
        classes = Counter(active.values())
        assert classes.pop(1) == 7 and max(classes.values()) == 3
        assert max(degrees[v] for v in active if active[v] != 1) == cap

    # Complete allowed rectangles for the rank-four limitation.
    for fixed, candidates, active in [(xk[1], ys, active_y), (yk[1][1:], xs, active_x)]:
        other = [v for v in candidates if v not in active and
                 LOW <= fixed[0]*v and fixed[-1]*v <= HIGH]
        assert len(other) >= 16 and len(fixed) in (6, 7)
        print("Core and free opposite positions", len(fixed), len(other))
    for rows, columns in [(xs, ys), (ys, xs)]:
        lengths = [
            bisect_right(rows, HIGH//y)-bisect_left(rows, (LOW+y-1)//y)
            for y in columns
        ]
        assert sum(lengths) == COUNT
        delta = LIMIT-F(COUNT+43*len(rows), 2)
        squared = sum(n*n for n in lengths)
        exponent = 2*delta*delta/squared
        assert exponent > 16
        print("Columns, maximum, squared lengths, exponent, tail",
              len(columns), max(lengths), squared, float(exponent), exp(-exponent))


def subset_xors(vectors):
    sums = [0]
    for v in vectors:
        sums += [z ^ v for z in sums]
    return sums


def frames():
    triples = [basis for basis in product(range(1, 8), repeat=3)
               if len(set(subset_xors(basis))) == 8]
    assert len(triples) == 168
    for mask in range(1, 8):
        counts = Counter(subset_xors(basis)[mask] for basis in triples)
        assert counts == Counter({j: 24 for j in range(1, 8)})
    assert subset_xors([1, 1])[3] == 0
    # For each graph, count every A preimage over each B coordinate.
    checked = 0
    for d in range(4):
        bases = {basis[:d] for basis in triples}
        for basis in bases:
            for tops in product(range(4), repeat=d):
                columns = [4*b+a for a, b in zip(tops, basis)]
                graph = subset_xors(columns)
                image = Counter(z//4 for z in graph)
                assert len(image) == 2**d and max(image.values()) == 1
                checked += 1
    print("Uniform frames and graph checks", len(triples), checked)


def parity(n):
    return n.bit_count() % 2


def extraction():
    # The first two root masks are queried. The third one is used without a root query.
    lists = []
    for m in range(16):
        labels = [1, 2]
        cols = [(m & 1) | ((m & 4) >> 1), ((m & 2) >> 1) | ((m & 8) >> 2)]
        hist = Counter(cols)
        widths = [sum(n*parity(x & y) for y, n in hist.items()) for x in labels]
        positions = [i for i in range(4) if m & (1 << i)]
        assert sum(widths) == len(positions)
        if positions:
            padded = sum(1 << (n-1).bit_length() for n in widths if n)
            assert padded < 2*len(positions)
        lists.append(positions)
    tests = needed = false_roots = missed = 0
    for support in range(1, 16):
        for probes in product(range(16), repeat=3):
            answers = [parity(support & m) for m in probes]
            chosen = next((j for j in range(2) if answers[j]), 2)
            m = probes[chosen]
            assert parity(support & m) == any(answers)
            positions = lists[m]
            lo, hi = -1, len(positions)-1
            while hi-lo > 1:
                mid = (lo+hi)//2
                prefix = m & ((1 << (positions[mid]+1))-1)
                if parity(prefix & support):
                    hi = mid
                else:
                    lo = mid
            hit = hi >= 0 and bool(support & (1 << positions[hi]))
            assert not any(answers) or hit
            tests += 1
            needed += chosen == 2 and answers[2]
            false_roots += not any(answers)
            missed += not hit
    assert needed and false_roots and missed
    print("Probe triples, needed fallback, even roots, failures",
          tests, needed, false_roots, missed)


def estimates():
    hit = F(".647153921898836")-6_151_504*F("1.919270195e-11")
    target = F(".504091771761")
    rank_six = (1-F(78, 930))*F(7, 16)
    rank_five = (F(3, 8)+F(3, 7))/2
    assert rank_five == F(45, 112)
    for rank, prob in [(6, rank_six), (5, rank_five)]:
        gross = hit*(1-(1-prob)**3)-F(108, 1 << 64)-3*F("1.13e-7")
        assert gross > target
        print("Rank, one probe, net annual", rank, float(prob), float(gross-F(".0040042001")))
    for n in (24, 25):
        caps = [(31_557_600-60-F(fee))/n for fee in ("5190747.013", "5481887.417")]
        print("Queries, historical, slower seconds", n, *map(float, caps))

    def odd(size, r):
        return (1-F(1, 2**r))/(2*(1-F(1, 2**size))*(1-F(1, 2**16)))

    worst = max((odd(7, r)+odd(6, 4-r))/2 for r in range(5))
    assert hit*(1-(1-worst)**3) < target
    print("Rank-four complete-block ceiling", float(worst))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    incidence()
    frames()
    extraction()
    estimates()
