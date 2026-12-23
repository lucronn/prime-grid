"""Independent search of two side distances in the original display strip."""

from collections import Counter
from itertools import combinations, product
from math import isqrt

from prime_thirteen_slopes import FIRST, LIMIT, ROWS, STEP, endpoints, strip_edges, two_widths

MIDS = set(ROWS)
RISES = set(range(-6, 7))
LINE = tuple(FIRST+i*STEP for i in ROWS)


def interval():
    lo, hi = LINE[0]-LIMIT, LINE[-1]+LIMIT
    flags = bytearray([1])*(hi-lo+1)
    for d in range(2, isqrt(hi)+1):
        # All values exceed the largest divisor we use.
        j = -lo % d
        flags[j::d] = bytes((hi-lo-j)//d+1)
    return {lo+j for j, value in enumerate(flags) if value}


def scan(primes):
    assert set(LINE) <= primes
    table = {}
    for m, center in enumerate(LINE):
        for length in range(1, min(center-LINE[0], LINE[-1]-center)+LIMIT+1):
            if center-length not in primes or center+length not in primes:
                continue
            # One endpoint has negative column offset. Recover its row
            # from the actual numeric gap, so either endpoint may be smaller.
            index, rem = divmod(length, STEP)
            if rem == 0:
                continue
            if rem <= LIMIT:
                h, k = rem, index
            else:
                h, k = STEP-rem, -index-1
            assert 0 < h <= LIMIT and h % 6 == 0
            assert m-k in ROWS and m+k in ROWS
            table.setdefault(h, set()).add((m, k))
    assert table == {h: s for h, s in strip_edges() if s}
    return table


def minimum_edges(edges):
    # Match rows to distinct rises using a subset DP. Any skipped row can be
    # covered afterwards, as can any rise missed by a maximum matching.
    masks = {0}
    for m in ROWS:
        choices = [1 << (k+6) for row, k in edges if m == row]
        masks.update({mask | bit for mask in masks for bit in choices})
    return 26-max(mask.bit_count() for mask in masks)


def check_pairs(table):
    missing = {h: (MIDS-{m for m, k in s}, RISES-{k for m, k in s})
               for h, s in table.items()}
    assert missing[6] == ({1, 3}, {-4, -3})
    result = []
    for a, b in combinations(sorted(table), 2):
        ma, ka = missing[a]
        mb, kb = missing[b]
        if ma.isdisjoint(mb) and ka.isdisjoint(kb):
            result.append((b, a, minimum_edges(table[a] | table[b]), 26-len(ka)-len(kb)))
    assert sorted(result) == two_widths()
    return sorted(b for b, a, _, _ in result if a == 6)


def repairs(edges):
    """Select a witnessing edge for each of the four missing conditions."""
    parts = [[e for e in edges if e[j] == value] for j, value in
             ((0, 1), (0, 3), (1, -4), (1, -3))]
    return {frozenset(choice) for choice in product(*parts)}


def statistics(table, widths):
    counts = Counter()
    by_hub = {}
    for h in widths:
        fixes = repairs(table[h])
        sites = min(sum(map(len, endpoints(s))) for s in fixes)
        triples = min(map(len, fixes))
        counts[sites, triples] += 1
        for s in fixes:
            left, right = endpoints(s)
            assert len(left) > 1
            if len(right) == 1:
                r, = right
                assert 0 <= r <= 2
                by_hub.setdefault(r, []).append(h)
        if h == 654:
            print("Minimum-prime repairs at 654",
                  [sorted(s) for s in fixes if sum(map(len, endpoints(s))) == sites])
    print("Minimum side primes and triples, occurrences", sorted(counts.items()))
    print("Shared right endpoints by row", by_hub)
    for r in (0, 1, 2):
        mids = {1, 3, r+3, r+4}
        required = {(m, r-m) for m in mids}
        assert [h for h in widths if required <= table[h]] == by_hub.get(r, [])
    print("Seven endpoints on one side", sorted(h for h, s in table.items()
          if any(set(range(0, 13, 2)) <= rows for rows in endpoints(s))))


def five(primes, table):
    from prime_thirteen_moments import NEAREST, line, sums
    replacement = line(LINE[6], STEP, NEAREST)
    assert set(replacement) <= primes and sums(replacement, 3) == sums(LINE, 3)
    h = 654
    q = LINE[1]+h
    incident = sorted(m for m, k in table[h] if m+k == 1)
    assert incident == list(range(1, 6))
    for m in incident:
        a = LINE[2*m-1]-h
        assert a+q == 2*LINE[m] and {a, q} <= primes
        print("Left, middle, right, signed rise", a, LINE[m], q, 1-m)
    shared = {p for p in replacement if min(abs(p-z) for z in LINE) == h}
    print("New sites shared with the power-sum match", sorted(shared))
    assert shared == {LINE[5]-h, LINE[7]+h}
    assert (6, 1) in table[h]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    primes = interval()
    table = scan(primes)
    widths = check_pairs(table)
    statistics(table, widths)
    five(primes, table)
