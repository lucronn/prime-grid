"""How far must the original mirrored paths extend to match through cubes?"""

from collections import Counter, defaultdict
from math import isqrt

from prime_thirteen_queens import FIRST, STEP, half_turn, linear, paths, rectangles, row_pairs
from prime_thirteen_queens_sums import degree, prime_paths, recover, triples


def matching(route, pools):
    # Rows a and b taking +h and -h contribute (a-b)h to T and (a²-b²)h
    # to the cubic condition. Absolute ranks put the six h in increasing order.
    rows = [(route.index(j)-6, route.index(-j)-6) for j in range(1, 7)]
    first = tuple(a-b for a, b in rows)
    second = tuple(a*a-b*b for a, b in rows)
    left = defaultdict(list)
    u, v, w, x, y, z = second
    for a, b, c, dot, _ in triples(pools[:3], first[:3]):
        left[dot, u*a+v*b+w*c].append((a,b,c))
    for d, e, f, dot, _ in triples(pools[3:], first[3:]):
        for a, b, c in left.get((-dot, -x*d-y*e-z*f), ()):
            if c < d:
                yield a, b, c, d, e, f


def board(line, widths):
    return {p+h for p in line for h in (0, *widths, *(-x for x in widths))}


def search(limit):
    sides = row_pairs(FIRST, STEP, limit)
    common = {(i, j): sorted(sides[i] & sides[j]) for i in sides for j in sides if i < j}
    counts = Counter()
    results = []
    for route in paths():
        pools = [common[pair] for pair in rectangles(route)]
        for widths in matching(route, pools):
            a, b, line = prime_paths(FIRST, STEP, route, widths)
            assert degree(a, b, 4) == 3
            distinct = len(set(a+b+line)) == 37
            full = len(board(line, widths)) == 169
            assert not full or distinct
            counts[distinct, full, half_turn(route)] += 1
            if distinct:
                results.append((widths[-1], widths, route, full))
    print("Radius tested, counts by distinct primes, distinct cells, half-turn", limit, counts)
    return sorted(results)


def guaranteed_splits():
    # For each rectangle select both signs of h equally often. Track the
    # number of selected pairs and half the total of their signed row indices.
    counts = Counter({(0, 0): 1})
    for i in range(1, 7):
        updated = Counter()
        for (size, rows), ways in counts.items():
            for take, shift in [(0, 0), (2, 0), (1, 0), (1, 0), (1, i), (1, -i)]:
                updated[size+take, rows+shift] += ways
        counts = updated
    assert counts[6, 0] == 1272
    return counts[6, 0]//2


def report(label, matches):
    radius, widths, route, _ = matches[0]
    print(label, len(matches), "minimum, multiplicity", radius,
          sum(r == radius for r, *_ in matches))
    a, b, line = prime_paths(FIRST, STEP, route, widths)
    cells = board(line, widths)
    primes = {n for n in cells if all(n % d for d in range(2, isqrt(n)+1))}
    assert set(a+b+line) <= primes
    print("Widths, route, cells, primes", widths, route, len(cells), len(primes))
    print("Prime paths", a, b)
    for k in range(1, 5):
        print("Power and sums", k, sum(n**k for n in a), sum(n**k for n in b))


def main():
    results = search(90_089)
    clean = [row for row in results if row[3]]
    lines = [row for row in clean if linear(row[2])]
    corners = [row for row in clean if row[1][0] == 6 and abs(row[2][0]) == abs(row[2][-1]) == 1]
    assert len(results) == 538 and all(half_turn(r) for _, _, r, _ in results)
    assert len(clean) == len({w for _, w, _, _ in clean}) == 534
    assert results[0] == clean[0] and results[0][0] < results[1][0]
    for label, matches in (("Complete", clean), ("Linear", lines), ("Corners", corners)):
        report(label, matches)
    small = [row for row in results if row[0] < STEP]
    assert [row[0] for row in small] == [20436, 24984, 29730]
    for radius, widths, route, _ in small:
        a, b, line = prime_paths(FIRST, STEP, route, widths)
        primes = set(a+b)-{line[6]}
        counts = [recover(primes, k) for k in range(1, 4)]
        assert counts == [guaranteed_splits(), 1, 1]
        print("Radius and balanced partitions in powers 1, 2 and 3", radius, counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
