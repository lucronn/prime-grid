"""Independent prime and incidence checks for single-width coverage."""

import csv
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path

from flint import fmpz


START = 14_933_623
STEP = 30_030
ROWS = range(13)
CORNERS = frozenset((0, 12, 13, 25))
MIDPOINTS = frozenset(ROWS)
DIRECTIONS = frozenset(range(-6, 7))


def census():
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as source:
        reader = csv.reader(source)
        assert next(reader) == ["length", "first", "step", "last"]
        for row in reader:
            length, first, step, last = map(int, row)
            assert last == first + (length-1)*step and step % 6 == 0
            for a in range(first, last-12*step+1, step):
                yield a, step


def ordinary_sieve(limit):
    """Index all odd numbers 2j + 1, without a per-row congruence sieve."""
    flags = bytearray([1]) * ((limit+1)//2)
    flags[0] = 0
    for p in range(3, isqrt(limit)+1, 2):
        if flags[p//2]:
            first = p*p//2
            flags[first::p] = bytes(1+(len(flags)-1-first)//p)
    return flags


def saved_widths(flags):
    low = START//2
    high = low + 6*STEP
    # Odd widths make both large right endpoints even. Test every even width.
    for j in range(1, low):
        if flags[low-j] and flags[high+j] and flags[high-j] and flags[low+j]:
            yield 2*j


def strip_widths(a, d):
    # If 3 does not divide h, one whole side is divisible by 3 and its two
    # required corners are distinct. At least one is a proper multiple.
    z = a+12*d
    for h in range(6, min(15_015, a-1), 6):
        if (fmpz(z+h).is_prime() and fmpz(a-h).is_prime()
                and fmpz(z-h).is_prime() and fmpz(a+h).is_prime()):
            yield h


def sites(m, k):
    """Rows 0..12 on the left, 13..25 on the right."""
    return m-k, 13+m+k


AP = {(m, k): sites(m, k) for m in ROWS for k in DIRECTIONS
      if abs(k) <= min(m, 12-m)}


def covers(marked):
    result = {(m, k) for (m, k), (i, j) in AP.items() if i in marked and j in marked}
    return {m for m, _ in result} == MIDPOINTS and {k for _, k in result} == DIRECTIONS


def geometry():
    # At most 3*4 endpoint pairs are possible on seven sites.
    eight = [CORNERS.union(s) for s in combinations(set(range(26))-CORNERS, 4)
             if covers(CORNERS.union(s))]
    assert len(eight) == 2
    for marks in eight:
        induced = {edge for edge, (i, j) in AP.items() if i in marks and j in marks}
        assert len(induced) == 16
        for e in induced:
            rest = induced - {e}
            assert len({m for m, _ in rest}) < 13 or len({k for _, k in rest}) < 13

    # The four corner edges are forced by m=0,12 and k=±6. They repeat
    # k=0 and m=6. For 14 triples each other midpoint and slope occurs once.
    def assign(remaining, missing, used):
        if not remaining:
            assert not missing and covers(used)
            yield used
            return
        k, *tail = remaining
        for m in missing:
            if (m, k) in AP:
                yield from assign(tail, missing - {m}, used.union(sites(m, k)))

    directions = sorted(DIRECTIONS - {-6, 0, 6}, key=abs, reverse=True)
    shortest = list(assign(directions, MIDPOINTS - {0, 6, 12}, CORNERS))
    assert Counter(map(len, shortest)) == {9: 8, 11: 16, 13: 8}
    assert set(eight).isdisjoint(shortest)
    return eight, shortest


def min_triples(edges):
    """Hall deficiency on midpoint subsets, with a bit for each signed rise."""
    neighbors = [0]*13
    for m, k in edges:
        neighbors[m] |= 1 << (k+6)
    union = [0]*(1 << 13)
    deficit = 0
    for mask in range(1, 1 << 13):
        bit = mask & -mask
        union[mask] = union[mask-bit] | neighbors[bit.bit_length()-1]
        deficit = max(deficit, mask.bit_count()-union[mask].bit_count())
    # A maximum matching uses 13 - deficit edges. Each unmatched vertex
    # needs an incident edge, possible because the projections are full.
    return 13 + deficit


def min_sites(edges):
    """Branch on a missing midpoint or rise. Each branch adds one incident pair."""
    clauses = [[] for _ in range(26)]
    for m, k in sorted(edges):
        i, j = sites(m, k)
        pair = (1 << i) | (1 << j)
        clauses[m].append(pair)
        clauses[19+k].append(pair)
    clauses.sort(key=len)
    pending = [0]
    seen = set()
    best = 26
    while pending:
        mask = pending.pop()
        if mask in seen or mask.bit_count() >= best:
            continue
        seen.add(mask)
        for clause in clauses:
            if not any(pair & mask == pair for pair in clause):
                pending.extend(mask | pair for pair in clause)
                break
        else:
            best = mask.bit_count()
    return best


def records(a, d, widths, prime):
    centers = [a+r*d for r in ROWS]
    assert all(map(prime, centers))
    for h in widths:
        assert h % 6 == 0
        sides = [c+offset for offset in (-h, h) for c in centers]
        marked = {i for i, n in enumerate(sides) if prime(n)}
        assert CORNERS <= marked
        edges = set()
        for (m, k), (i, j) in AP.items():
            if i in marked and j in marked:
                assert centers[m]-sides[i] == sides[j]-centers[m] == h+k*d
                edges.add((m, k))
        mids = len({m for m, _ in edges})
        rises = len({k for _, k in edges})
        bits = sum(1 << i for i in marked)
        record = a, d, h, bits % 8192, bits >> 13, len(edges), mids, rises
        distinct = len(set(centers+sides)) == 39
        yield record, marked, edges, distinct


def verify(name, rows, geometry_masks, digest):
    eight, shortest = geometry_masks
    totals = Counter()
    lines = Counter()
    leaders = {}
    costs = Counter()
    repeated = []
    first_joint = None
    narrow = Counter()
    check = sha256()
    for record, marked, edges, distinct in rows:
        check.update((" ".join(map(str, record))+"\n").encode("ascii"))
        a, d, h, _, _, n, m, k = record
        if not distinct:
            repeated.append(record)
            continue
        labels = ["corners"]
        if m == 13:
            labels.append("midpoints")
        if k == 13:
            labels.append("directions")
        if m == k == 13:
            labels.append("both")
            short = [s for s in shortest if s <= marked]
            size = min_triples(edges)
            assert bool(short) == (size == 14)
            cheap = any(s <= marked for s in eight)
            site_count = min_sites(edges)
            assert cheap == (site_count == 8)
            costs[site_count, size] += 1
            choice = h, a, d, site_count, size
            if first_joint is None or choice < first_joint:
                first_joint = choice
            if cheap:
                labels.append("8 sites")
            if short:
                labels.append("14 triples")
                if any(len(s) == 9 for s in short):
                    labels.append("9 sites with 14 triples")
                if any(all(i in marked for i in range(offset, offset+13, 2))
                       for offset in (0, 13)):
                    labels.append("one side")
        for label in labels:
            totals[label] += 1
            lines[label, a, d] += 1
            if (a, d) == (START, STEP) and h < 15_015:
                narrow[label] += 1
            key = h, a, d, n
            leaders[label] = min(key, leaders.get(label, key))
    assert check.hexdigest() == digest
    assert narrow == {"corners": 7}
    assert totals["9 sites with 14 triples"] == totals["14 triples"]
    print(name, "repeated", repeated, "counts by minimum endpoints and triples", sorted(costs.items()))
    print("First joint solution and separate cost minima", first_joint)
    for label in sorted(totals):
        print(label, totals[label], "lines", sum(k == label for k, _, _ in lines), "first", leaders[label])
    return totals


def main():
    masks = geometry()
    flags = ordinary_sieve(2*START+12*STEP)
    saved = records(START, STEP, saved_widths(flags), lambda n: flags[n//2])
    local = verify("Saved", saved, masks,
                   "a0df055f06ef623707a6cc86e28bb4585f72da33f5d18b12c688c0dea94ab33b")
    assert [local[k] for k in ("corners", "midpoints", "directions", "both")] == [7030, 583, 566, 298]
    assert local["8 sites"] == 100 and local["14 triples"] == 90
    del flags
    windows = list(census())
    assert len(windows) == len(set(windows)) == 596
    strips = (record for a, d in windows for record in
              records(a, d, strip_widths(a, d), lambda n: fmpz(n).is_prime()))
    panel = verify("Strips", strips, masks,
                   "6644d25f9977fd38a28e31c83c69c8e2e073ba68807c38ad23f79cfec455f81b")
    assert [panel[k] for k in ("corners", "midpoints", "directions", "both")] == [2635, 168, 151, 81]
    assert panel["8 sites"] == 32 and panel["14 triples"] == 19


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and geometry assertions")
    main()
