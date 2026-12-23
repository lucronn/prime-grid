"""Exact four-seed check using a prime sieve and Boolean sums of row indices."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd, isqrt
from pathlib import Path
from sys import argv

from prime_thirteen_slopes_check import START, STEP, ordinary_sieve


LOW = START - 6
HIGH = START + 12*STEP + 6
RADIUS = 288_460
CAP = HIGH + LOW - 3
BITS = [tuple(i for i in range(8) if byte >> i & 1) for byte in range(256)]


def targets(flags):
    groups = {1: set(), 2: set()}
    for i in range(13):
        for offset in range(-6, 7):
            n = START + i*STEP + offset
            prime = all(n % j for j in range(2, isqrt(n)+1))
            assert prime == bool(n & 1 and flags[n//2])
            if prime:
                groups[n % 3].add(n)
    assert [len(groups[r]) for r in (1, 2)] == [23, 12]
    for group in groups.values():
        first = min(group)
        assert gcd(*(v-first for v in group)) == 6
    return groups


def gaps():
    # All descendants have the form x + gap*j/2^k. The odd part of
    # the gap divides 6. Same-class odd seeds have gap divisible by 6.
    for gap in range(HIGH-LOW+1, HIGH-LOW+2*RADIUS+1):
        if gap % 6:
            continue
        odd = gap
        while odd % 2 == 0:
            odd //= 2
        if 6 % odd == 0:
            yield gap


def pack(indices, width):
    data = bytearray((width+7)//8)
    for i in indices:
        data[i//8] |= 1 << (i % 8)
    return int.from_bytes(data, "little")


def dense_means(known, frontier, span):
    """Prime candidates at x+6i can only come from two like-parity indices.

    For i=2a+r and j=2b+r the midpoint index is a+b+r. Translate
    the bit set of all possible b by a+r for each new i. Diagonal
    pairs only repeat old positions, which are stripped at the end.
    """
    masks = [pack((j//2 for j in known if j % 2 == r), span//2+1) for r in (0, 1)]
    possible = 0
    for i in frontier:
        possible |= masks[i % 2] << ((i+1)//2)
    possible &= ~pack(known, span+1)
    assert possible.bit_length() <= span+1
    for block, byte in enumerate(possible.to_bytes((span+8)//8, "little")):
        if byte:
            for offset in BITS[byte]:
                yield 8*block + offset


def arrivals(x, y, group, flags):
    """A pair need only be evaluated in the round its later parent arrives."""
    span = (y-x)//6
    assert all((p-x) % 6 == 0 for p in group)
    remaining = {(p-x)//6 for p in group}
    known = {0, span}
    frontier = known.copy()
    counts = [2]
    levels = {x: 0, y: 0}
    while remaining:
        if len(known) < 256:
            possible = {(i+j)//2 for i in frontier for j in known if (i+j) % 2 == 0}
            possible -= known
        else:
            possible = dense_means(known, frontier, span)
        added = {m for m in possible if flags[x//2 + 3*m]}
        if not added:
            return None, counts
        for m in remaining & added:
            assert any(j != m and 2*m-j in known for j in frontier)
        for m in added:
            levels[x+6*m] = len(counts)
        remaining -= added
        known.update(added)
        frontier = added
        counts.append(len(known))
    assert group <= levels.keys() and len(levels) == counts[-1]
    return levels, counts


def search(flags, groups):
    found = {1: [], 2: []}
    stages = Counter()
    tested = []
    for gap in gaps():
        start = max(LOW-RADIUS, HIGH+1-gap)
        stop = min(LOW-1, HIGH+RADIUS-gap)
        for x in range(start + (start+1) % 2, stop+1, 2):
            y = x+gap
            r = x % 3
            if r == 0:
                continue
            radius = max(LOW-x, y-HIGH)
            assert LOW-RADIUS <= x < LOW and HIGH < y <= HIGH+RADIUS
            stages[r, gap, "placements"] += 1
            if not flags[x//2] or not flags[y//2]:
                continue
            stages[r, gap, "primes"] += 1
            levels, counts = arrivals(x, y, groups[r], flags)
            tested.append((r, gap, radius, len(counts) > 1))
            if len(counts) > 1:
                stages[r, gap, "first mean"] += 1
            if levels:
                found[r].append((radius, x, y, levels))
                print("Success, class, radius, seeds, cumulative counts", r, radius, x, y, counts)
                print("First rounds", [(p, levels[p]) for p in sorted(groups[r])])
    print("Stages through joint radius", sorted(stages.items()))
    for r, entries in found.items():
        best = min(radius for radius, *_ in entries)
        filtered = Counter((gap, first) for c, gap, radius, first in tested if c == r and radius <= best)
        print("Class, minimum radius, ties, prime pairs by gap and first-mean success",
              r, best, sum(radius == best for radius, *_ in entries), sorted(filtered.items()))
    return found


def inside_rounds(cells):
    """Any prime without a generating pair must be an input."""
    def means(known):
        return cells.intersection((a+b)//2 for a, b in combinations(known, 2))

    forced = cells - means(cells)
    rounds = dict.fromkeys(forced, 0)
    for depth in (1, 2):
        for p in means(rounds) - rounds.keys():
            rounds[p] = depth
    assert rounds.keys() == cells
    return forced, rounds


def check_table(name, table, cells, inputs, depth):
    """A topological arithmetic replay followed by a backward ancestry check."""
    assert type(table) is list
    parents = {}
    levels = {}
    for row in table:
        assert type(row) is list and len(row) in (1, 3)
        assert all(type(v) is int and 2 <= v <= CAP for v in row)
        p, *pair = row
        assert p not in levels and all(p % i for i in range(2, isqrt(p)+1))
        if pair:
            a, b = pair
            assert a in levels and b in levels and a < p < b and a+b == 2*p
            levels[p] = 1+max(levels[a], levels[b])
        else:
            levels[p] = 0
        parents[p] = pair

    assert {p for p in parents if not parents[p]} == inputs
    if name == "inside":
        assert levels.keys() == cells
    else:
        assert all(p < LOW or p > HIGH for p in inputs)
        assert cells <= levels.keys() and cells.isdisjoint(inputs)
        assert max(LOW-min(inputs), max(inputs)-HIGH) == (LOW-3 if name == "three" else RADIUS)
    assert max(levels[p] for p in cells) == depth
    needed = set(cells)
    for p in reversed(parents):
        if p in needed:
            needed.update(parents[p])
    assert needed == parents.keys()
    print(name, "rows, inputs, target counts by proof depth", len(table), len(inputs),
          sorted(Counter(levels[p] for p in cells).items()))
    return levels


def check_viewer(cells, found):
    html = Path(__file__).with_name("prime_thirteen_square_seeds.html").read_text(encoding="utf-8")
    marker = '<script type="application/json" id="proofs">'
    assert html.count(marker) == 1
    raw, end, _ = html.split(marker, 1)[1].partition("</script>")
    assert end
    pairs = json.loads(raw, object_pairs_hook=list)
    assert len(pairs) == 3
    tables = dict(pairs)
    assert tables.keys() == {"three", "four", "inside"}
    seeds = {3, 18_485_251, 28_540_931}
    check_table("three", tables["three"], cells, seeds, 15)
    for start in combinations(sorted(seeds), 2):
        known = set(start)
        while True:
            means = {(a+b)//2 for a, b in combinations(known, 2)}
            extra = {p for p in means-known if all(p % i for i in range(2, isqrt(p)+1))}
            if not extra:
                break
            known.update(extra)
        assert len(known) == (3 if 3 in start else 2) and not cells.intersection(known)
        print("Two of the three seeds, complete closure", start, sorted(known))
    first, = found[1]
    second, = found[2]
    inputs = set(first[1:3] + second[1:3])
    exact = first[3] | second[3]
    displayed = check_table("four", tables["four"], cells, inputs, 17)
    assert all(exact[p] == level for p, level in displayed.items())
    forced, expected = inside_rounds(cells)
    assert check_table("inside", tables["inside"], cells, forced, 2) == expected
    print("Proof digest", sha256(raw.strip().encode()).hexdigest())


def depth_rows(path, flags):
    rows = set()
    for line in Path(path).read_text().splitlines():
        parts = line.split()
        if len(parts) != 3 or not all(s.isascii() and s.isdecimal() for s in parts):
            continue
        d, x, y = map(int, parts)
        assert (d, x, y) not in rows
        assert d > 0 and (1 << 14) % d == 0 and gcd(x-3, y-3) == 2*d
        assert x % 3 == 1 and y % 3 == 2
        for p in (x, y):
            assert HIGH < p <= CAP and p % 2 and flags[p//2]
        rows.add((d, x, y))
    assert len(rows) == 16_466
    return rows


def main():
    if len(argv) not in (1, 3):
        raise SystemExit("Usage: prime_thirteen_square_seeds_check.py [depth.txt depth_check.txt]")
    assert LOW-RADIUS > 3
    assert list(gaps()) == [393_216, 786_432]
    flags = ordinary_sieve(CAP if len(argv) == 3 else HIGH+RADIUS)
    groups = targets(flags)
    cells = groups[1] | groups[2]
    found = search(flags, groups)
    # Opposite-class pairs have means divisible by 3 and strictly above 3.
    # Each class therefore needs two seeds, and the solutions combine freely.
    joint = []
    for (r, x, y, first), (s, u, v, second) in product(found[1], found[2]):
        all_levels = first | second
        assert cells <= all_levels.keys()
        joint.append((max(r, s), (x, y), (u, v), max(all_levels.values())))
    print("Joint solutions", sorted(joint))
    assert min(row[0] for row in joint) == RADIUS
    assert any(row[1:3] == ((14_769_847, 15_556_279), (14_796_017, 15_582_449)) for row in joint)
    check_viewer(cells, found)
    if len(argv) == 3:
        reference = depth_rows(argv[1], flags)
        assert reference == depth_rows(argv[2], flags)
        print("Matching distinct depth rows", len(reference))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
