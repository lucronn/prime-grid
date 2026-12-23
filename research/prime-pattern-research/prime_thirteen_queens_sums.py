"""Exact power sums for mirrored prime paths across the 596 saved windows."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import comb

from prime_thirteen_queens import FIRST, STEP, RANGE, half_turn, paths, rectangles, row_pairs, windows


def split(values):
    """Subset totals grouped by size, without knowing the two original paths."""
    return [Counter(map(sum, combinations(values, size))) for size in range(len(values)+1)]


def recover(values, degree):
    # A radix above the sum of all values keeps the two sums independent.
    radix = sum(values)+1
    powers = sorted(x**degree if degree else radix*x*x+x for x in values)
    total = sum(powers)
    assert len(set(powers)) == 24 and total % 2 == 0
    # Fix the smallest prime on the left to identify complementary partitions.
    a = split(powers[1::2])
    b = split(powers[2::2])
    assert sum(sum(c.values())*sum(b[11-k].values()) for k, c in enumerate(a[:12])) == comb(23, 11)
    return sum(count*b[11-k][total//2-powers[0]-x] for k, c in enumerate(a[:12])
               for x, count in c.items())


def prime_paths(first, step, route, widths):
    columns = tuple(-x for x in reversed(widths)) + (0,) + widths
    line = tuple(first+i*step for i in range(13))
    a = tuple(p+columns[j+6] for p, j in zip(line, route))
    b = tuple(p-columns[j+6] for p, j in zip(line, route))
    assert sum(line) == sum(a) == sum(b)
    return a, b, line


def degree(a, b, limit):
    for k in range(2, limit+1):
        if sum(p**k for p in a) != sum(p**k for p in b):
            return k-1
    return limit


def triples(pools, weights):
    """Boundary offsets, sum of row times column and squared width sum modulo STEP."""
    x, y, z = weights
    first, second, third = pools
    for b in second:
        for a in first:
            if a >= b:
                break
            for c in reversed(third):
                if c <= b:
                    break
                yield a, b, c, x*a+y*b+z*c, (a*a+b*b+c*c) % STEP


def count(first, step, layout, sides):
    allowed = {(i, j): sorted(sides[i] & sides[j]) for i in sides for j in sides if i < j}
    matches = []
    total = 0
    for route, pair_order, weights in layout:
        pools = [allowed[p] for p in pair_order]
        if not all(pools):
            continue
        # T=sum(i*x_i), S=sum(h_j^2). The two squared sums minus the line's
        # are 2*(S + step*T) and 2*(S - step*T). Test T=0 or S=0 mod 30,030.
        by_dot, by_square = defaultdict(list), defaultdict(list)
        ends = Counter()
        for a, b, c, dot, residue in triples(pools[:3], weights[:3]):
            ends[c] += 1
            by_dot[dot].append((a, b, c))
            by_square[residue].append((a, b, c, dot))
        if not ends:
            continue
        before = {d: sum(n for c, n in ends.items() if c < d) for d in pools[3]}
        for d, e, f, dot, residue in triples(pools[3:], weights[3:]):
            total += before[d]
            for a, b, c in by_dot.get(-dot, ()):
                if c >= d:
                    continue
                widths = (a, b, c, d, e, f)
                left, right, line = prime_paths(first, step, route, widths)
                power = degree(left, right, 5)
                assert power >= 2
                matches.append(("pair", power, widths, route))
            for a, b, c, prefix in by_square.get(-residue % STEP, ()):
                if c >= d:
                    continue
                widths = (a, b, c, d, e, f)
                if sum(h*h for h in widths) != step*abs(prefix+dot):
                    continue
                left, right, line = prime_paths(first, step, route, widths)
                power = max(degree(x, line, 3) for x in (left, right))
                assert power >= 2
                matches.append(("line", power, widths, route))
    counts = tuple(sum(key == target and degree_ >= k for key, degree_, *_ in matches)
                   for target, bound in (("pair", 5), ("line", 3)) for k in range(2, bound+1))
    return (first, step, total, *counts), matches


def main():
    layout = []
    for route in paths():
        weights = tuple(route.index(j)-route.index(-j) for j in range(1, 7))
        layout.append((route, rectangles(route), weights))
    rows = []
    all_matches = []
    for first, step in windows():
        row, matches = count(first, step, layout, row_pairs(first, step))
        rows.append(row)
        all_matches.extend((first, step, *m) for m in matches)
        if first == FIRST and step == STEP:
            assert row[2:] == (23_868, 1, 0, 0, 0, 0, 0)
            (_, _, widths, route), = matches
            a, b, line = prime_paths(first, step, route, widths)
            mixed = (set(a) | set(b)) - {line[6]}
            checks = [recover(mixed, k) for k in (1, 2)]
            assert checks == [282, 1]
            print("Original paths", a, b)
            print("Sum and square partitions", checks)
            for k in (1, 2, 3):
                print("Degree, path A, B, center", k, *(sum(x**k for x in p) for p in (a, b, line)))
    text = "".join(" ".join(map(str, r))+"\n" for r in rows)
    digest = sha256(text.encode("ascii")).hexdigest()
    print("Panel SHA-256", digest)
    assert digest == "dcfed7a8ae9217978b0ff317c86be926dc4a8b64a2f4b61b64c472e839d7941a"
    print("First window", rows[0])
    print("Totals", [sum(col) for col in list(zip(*rows))[2:]])
    print("Window counts", [sum(bool(n) for n in col) for col in list(zip(*rows))[2:]])
    print("Categories by half-turn", Counter((key, k, half_turn(route))
          for _, _, key, k, _, route in all_matches))
    print("First examples")
    for category in sorted({(key, k) for _, _, key, k, *_ in all_matches}):
        print(next(m for m in all_matches if m[2:4] == category))
    partitions = Counter()
    seen = set()
    for first, step, key, k, widths, route in all_matches:
        assert key == "pair"
        a, b, line = prime_paths(first, step, route, widths)
        mixed = frozenset((set(a) | set(b)) - {line[6]})
        seen.add(mixed)
        squares = recover(mixed, 2)
        # The returned paths already give one partition matching both totals.
        both = recover(mixed, 0) if squares > 1 else 1
        assert 1 <= both <= squares
        partitions[squares, both] += 1
        if squares > 1:
            print("Ambiguity", first, step, widths, route, squares, both)
    print("Distinct sets, partition histogram", len(seen), partitions)
    assert len(seen) == 505 and partitions == {(1, 1): 504, (2, 2): 1}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
