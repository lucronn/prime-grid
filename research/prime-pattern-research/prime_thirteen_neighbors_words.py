"""Check the two neighbor lists, then trace the possible patterns of signs."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path

from prime_thirteen_neighbors import START, GAP, FULL, HALF, windows, least_factor
from prime_thirteen_holdout_check import prime


def pattern(l, r):
    return "".join("B" if l & r & (1 << i) else "L" if l & (1 << i) else "R"
                   for i in range(13))


def words(l, r):
    """Enumerate both readings independently at every double-prime row."""
    assert l | r == FULL
    choices = [("LR" if v == "B" else v) for v in pattern(l, r)]
    return ["".join(w) for w in product(*choices)]


def periodic_counts(l, r):
    counts = []
    for k in range(1, 14):
        size = 1
        for j in range(k):
            block = sum(1 << i for i in range(j, 13, k))
            size *= int(l & block == block) + int(r & block == block)
        counts.append(size)
    return counts


def study(events):
    stats = Counter()
    fixed = Counter()
    shortest = []
    blocks = []
    for a, step, d, l, r in events:
        assert gcd(a-d, step) == gcd(a+d, step) == 1 and l and r
        options = words(l, r)
        counts = periodic_counts(l, r)
        assert counts == [sum(w[:-k] == w[k:] for w in options) for k in range(1, 14)]
        period = next(k for k, count in enumerate(counts, 1) if count)
        stats[period] += 1
        if len(options) == 1:
            fixed[period] += 1
        shortest.append((period, d, a, pattern(l, r), [w for w in options if w[:-period] == w[period:]]))
        for n in (1, 2, 3):
            template = ("L"*n+"R"*n)*8
            for phase in range(2*n):
                word = template[phase:phase+13]
                if word in options:
                    blocks.append((n, phase, d, a, pattern(l, r), word))
    print("Shortest possible period by distance", sorted(stats.items()))
    print("Single readings", sorted(fixed.items()))
    print("Minima", [row for row in shortest if row[0] == min(stats)])
    print("Fixed minima", [row for row in shortest if row[0] == min(fixed) and "B" not in row[3]])
    print("One to three per side", blocks)


def original(x):
    return sum(int(prime(START+i*GAP+x)) << i for i in range(13))


def rows(mask):
    return [i+1 for i in range(13) if mask & (1 << i)]


def near_misses():
    for d in range(2, HALF+1, 2):
        l, r = original(-d), original(d)
        assert l | r != FULL
        if (l | r).bit_count() == 12:
            i, = rows(FULL ^ (l | r))
            p = START+(i-1)*GAP
            print("Near miss, blank row, factors", d, i, least_factor(p-d), least_factor(p+d))
    masks = {x: original(x) for x in range(-230, 231) if x}
    pairs = [(x, y) for x, y in combinations(masks, 2) if masks[x] | masks[y] == FULL]
    print("Signed pairs", pairs)
    inside = {mask for x, mask in masks.items() if abs(x) < 230 and mask}
    possible = {m | n for m in inside for n in inside}
    # Find the smallest subset of rows no two inner columns can cover.
    for k in range(1, 14):
        failures = []
        for subset in combinations(range(13), k):
            needed = sum(1 << i for i in subset)
            if not any(needed & available == needed for available in possible):
                failures.append(rows(needed))
        if failures:
            break
    print("Required row subsets, first", len(failures), failures[:2])
    print("Inner masks", len(inside), "maximum coverage", max(m.bit_count() for m in possible))
    for x, y in pairs:
        print(x, rows(masks[x]), y, rows(masks[y]), "overlaps", rows(masks[x] & masks[y]))


def extension():
    d = 1_223_634
    def values(i):
        p = START+i*GAP
        offset = d if i % 6 >= 3 else -d
        return p, p+offset, p-offset
    for i in range(-1, 14):
        p, chosen, other = values(i)
        factors = [least_factor(x) for x in (p, chosen, other)]
        print(i+1, p, chosen, other, [0 if f == x else f
                                    for f, x in zip(factors, (p, chosen, other), strict=True)])
        if 0 <= i < 13:
            assert factors[:2] == [p, chosen] and factors[-1] < other
    for index in (0, 1):
        for start, direction in ((-1, -1), (13, 1)):
            i = start
            while prime(values(i)[index]):
                i += direction
            n = values(i)[index]
            print(["center", "side"][index], "first failed row", i+1, n, least_factor(n))
    for phase in range(6):
        first = last = phase
        while prime(values(first-6)[1]):
            first -= 6
        while prime(values(last+6)[1]):
            last += 6
        print("Phase, outer rows and factors", phase, first+1, last+1,
              least_factor(values(first-6)[1]), least_factor(values(last+6)[1]))


def reused(events):
    tables = {}
    for a, step, d, l, r in events:
        assert (a, step) == (START, GAP)
        entries = {a+i*step+sign*d: (i, sign)
                   for sign, mask in [(-1, l), (1, r)]
                   for i in range(13) if mask & (1 << i)}
        assert len(entries) == l.bit_count()+r.bit_count()
        tables[d] = entries
    common = {}
    for (_, _, d, l, r), (_, _, e, u, v) in combinations(events, 2):
        shared = tables[d].keys() & tables[e].keys()
        expected = 0
        for x, first in ((-d, l), (d, r)):
            for y, second in ((-e, u), (e, v)):
                jump, residue = divmod(x-y, GAP)
                if residue == 0 and abs(jump) <= 12:
                    moved = first << jump if jump >= 0 else first >> -jump
                    expected += (moved & second).bit_count()
        assert len(shared) == expected
        if shared:
            common[d, e] = expected
    print("Overlaps", len(common), sorted(Counter(common.values()).items()),
          "distinct side primes", len(set().union(*tables.values())))
    print("Maximum overlap", [p for p, n in common.items() if n == max(common.values())])
    d, e = 1_223_634, 1_313_724
    for a, b in ((d, e), (e, d)):
        path = {n for n, (i, sign) in tables[a].items()
                if ((i % 6 < 3) == (a == d)) == (sign == -1)}
        assert len(path) == 13
        print(a, "path only here", sorted(path - tables[b].keys()),
              "extra primes", sorted(tables[a].keys()-path))


def unit_check():
    # A different step-matched run is necessary for one sign to cover all rows.
    lines = windows()
    closest = min(abs(b-a) for (a, step), (b, delta) in combinations(lines, 2)
                  if step == delta and lines[a, step] != lines[b, delta])
    assert closest > HALF and [a for a, step in lines if step == GAP] == [START]
    print("Closest separate runs at equal step", closest)
    max_factor = max(step//GAP for a, step in lines)
    assert max_factor >= 13
    boundary = [(a, step) for a, step in lines if a-HALF <= max_factor]
    print("Small starts", boundary)
    for a, step in boundary:
        for q in range(2, max_factor+1):
            if step % q or any(q % k == 0 for k in range(2, isqrt(q)+1)):
                continue
            # The left column is composite on rows 2…13. Test the right there.
            print(q, "right failure on zero-based row",
                  next(i for i in range(1, 13) if not prime(2*a-q+i*step)))
    for q in range(2, 14):
        if GAP % q == 0 and all(q % k for k in range(2, isqrt(q)+1)):
            assert any(not prime(2*START-q+i*GAP) for i in range(1, 13))


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("primary", type=Path)
    cli.add_argument("replay", type=Path)
    args = cli.parse_args()
    data = args.primary.read_text().splitlines()
    assert Counter(data) == Counter(args.replay.read_text().splitlines())
    print("Same records", len(data))
    for kind in ("H", "E"):
        events = [tuple(map(int, row.split()[1:])) for row in data if row.startswith(kind+" ")]
        print(kind, len(events))
        study(events)
        if kind == "E":
            reused(events)
    near_misses()
    extension()
    unit_check()


if __name__ == "__main__":
    main()
