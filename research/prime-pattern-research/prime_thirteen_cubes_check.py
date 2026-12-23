"""Independent search by opposite sums and reflected pairs of parallel faces.

Rows increase from 0 to 12. Offsets are in integer columns. For a fixed
opposite sum K, a single test at (r,x) also tests (12-r,K-x). This leaves
two four-point faces to find. No lists of hits or primality data are inputs.
"""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import isqrt
from time import process_time


START = 14_933_623
STEP = 30_030
LIMIT = 15_014
ROWS = set(range(13))


def sieve():
    """The interval fits in half a megabyte. Mark every divisor directly."""
    lo = START - LIMIT
    hi = START + 12 * STEP + LIMIT
    flags = bytearray([1]) * (hi - lo + 1)
    assert lo > isqrt(hi)
    for d in range(2, isqrt(hi) + 1):
        first = -lo % d
        flags[first::d] = bytes((hi - lo - first) // d + 1)
    return [{x for x in range(-LIMIT, LIMIT+1) if flags[LIMIT + r*STEP + x]}
            for r in range(13)]


def subset_points(rises, increments, start):
    sites = {(0, start)}
    for rise, dx in zip(rises, increments, strict=True):
        sites |= {(r+rise, x+dx) for r, x in sites}
    return frozenset(sites)


def radius(points):
    return max(abs(x) for r, x in points)


def centers(points):
    return {r for r, x in points if x == 0}


def report(name, solutions, expected):
    assert len(solutions) == len(set(solutions)) == expected
    for sites in solutions:
        assert len(sites) == 16 and {r for r, x in sites} == ROWS
    data = repr(sorted(tuple(sorted(points)) for points in solutions)).encode()
    print(name, len(solutions), sha256(data).hexdigest())


def high_counts(rows):
    """At six or eight centers all nonzero horizontal steps have equal magnitude.

    Reverse horizontal signs for the counting argument. Equal sums form an
    antichain among subsets of the nonzero steps. With three nonzero steps
    and six centers the three equal sums must be one full middle layer.
    With four steps any antichain of size >=5 must consist of pairs. Five
    equal pair sums already force every step equal. With two nonzero steps
    and eight centers the two singletons have equal weight.
    """
    layouts = [rises for rises in combinations_with_replacement(range(1, 13), 4)
               if sum(rises) == 12 and centers(subset_points(rises, (0,)*4, 0)) == ROWS]
    assert layouts == [(1, 2, 3, 6), (1, 2, 4, 5)]
    masks = Counter()
    hits = {6: [], 8: []}
    for rises in layouts:
        for increments in product((-1, 0, 1), repeat=4):
            for start in range(-4, 5):
                sites = subset_points(rises, increments, start)
                count = len(centers(sites))
                if len(sites) != 16 or count not in hits:
                    continue
                masks[count] += 1
                scales = set(range(2, LIMIT // radius(sites) + 1, 2))
                for r, x in sites:
                    if x:
                        scales = {h for h in scales if h*x in rows[r]}
                for h in scales:
                    hits[count].append(frozenset((r, h*x) for r, x in sites))
    assert masks == {6: 100, 8: 40}
    report("six centers", hits[6], 0)
    report("eight centers", hits[8], 4)
    assert sorted(map(radius, hits[8])) == [1920, 6176, 6618, 13080]
    return min(hits[8], key=radius)


def reflected(rows, k):
    return [{x for x in rows[r] if k-x in rows[12-r]} for r in range(8)]


def complete(k, j, x, y, a, b):
    """Complete two faces by reflection. Their other two steps are forced."""
    lower = {(base+i, start+offset)
             for base, start in ((0, x), (j, y))
             for i, offset in enumerate((0, a, b, a+b))}
    sites = lower | {(12-r, k-u) for r, u in lower}
    if len(sites) != 16:
        return None
    assert sites == subset_points((1, 2, j, 9-j), (a, b, y-x, k-x-y-a-b), x)
    return frozenset(sites)


def faces(options, base):
    """Join the two diagonals of the face on their common sum."""
    for x, last, second in product(options[base], options[base+3], options[base+1]):
        if x + last - second in options[base+2]:
            yield x, second-x, last-second


def nearest(rows):
    for k in {x+y for x, y in product(rows[0], rows[12])}:
        options = reflected(rows, k)
        starts = defaultdict(list)
        for x, a, b in faces(options, 0):
            starts[a, b].append(x)
        for j in (3, 4):
            for y, a, b in faces(options, j):
                for x in starts.get((a, b), ()):
                    points = complete(k, j, x, y, a, b)
                    if points:
                        yield points


def anchored_faces(options):
    """At least one of rows 0, 1, 2 must have its original prime."""
    if 0 in options[0]:
        for a, b in product(options[1], options[2]):
            if a+b in options[3]:
                yield 0, a, b
    for x, last in product(options[0], options[3]):
        if 0 in options[1] and x+last in options[2]:
            yield x, -x, last
        if 0 in options[2] and x+last in options[1]:
            yield x, last, -x


def three_of_five(rows):
    """The first face is the only source of rows 0 through 2.

    Row 3 can be in either face. The second face alone supplies row 4.
    All reflected rows are >=5. Only enumerate translations still able
    to supply the necessary centers among these five rows.
    """
    possible = Counter(k for r in range(8, 13) for k in rows[r])
    for k, count in possible.items():
        if count < 3:
            continue
        options = reflected(rows, k)
        for x, a, b in set(anchored_faces(options)):
            first = (x, x+a, x+b, x+a+b)
            need = 3 - first.count(0)
            for j in (3, 4):
                # A center in row j forces y=0, one in row j+1 forces y=-a.
                forced = []
                if j == 4 or first[-1]:
                    forced.append(0)
                if j == 3:
                    forced.append(-a)
                if need > len(forced):
                    continue
                starts = set(forced) if need > 0 else options[j]
                for y in starts:
                    if y not in options[j] or y+a not in options[j+1]:
                        continue
                    if y+b not in options[j+2] or y+a+b not in options[j+3]:
                        continue
                    points = complete(k, j, x, y, a, b)
                    if points and len(centers(points) & set(range(5))) >= 3:
                        yield points


def companions(rows, require_one):
    """Row 4 fixes the second face's start. Optionally also require row 1."""
    for k in rows[8]:
        if require_one and k not in rows[11]:
            continue
        options = reflected(rows, k)
        for j in (3, 4):
            for p, q in product(options[j+2], options[j+3]):
                a = q-p
                y = -a if j == 3 else 0
                b = p-y
                if y not in options[j] or y+a not in options[j+1]:
                    continue
                starts = (-a,) if require_one else options[0]
                for x in starts:
                    if x not in options[0] or x+a not in options[1]:
                        continue
                    if x+b not in options[2] or x+a+b not in options[3]:
                        continue
                    points = complete(k, j, x, y, a, b)
                    if points:
                        yield points


def main():
    start = process_time()
    rows = sieve()
    assert all(0 in row for row in rows)

    def strip(bound):
        return [{x for x in row if abs(x) <= bound} for row in rows]

    eight = high_counts(rows)
    closest = list(nearest(strip(238)))
    report("all through 238", closest, 1)
    assert closest[0] == subset_points((1, 2, 3, 6), (42, -60, 0, -198), 196)
    assert radius(closest[0]) == 238 and not centers(closest[0])

    # Up to 5436 every cover by three needs the unique eight-center cube.
    # The remaining two must cover 0..4, so one of them hits at least three.
    first = sorted(three_of_five(strip(5436)), key=radius)
    report("three of five through 5436", first, 4)
    assert [(radius(p), sorted(centers(p))) for p in first] == [
        (4488, [0, 2, 3, 5]), (4900, [0, 2, 4, 6]),
        (5346, [2, 3, 4, 5]), (5436, [0, 1, 2, 3])]
    assert centers(eight) == set(range(5, 13))
    assert ROWS - centers(eight | first[0]) == {1, 4}
    covering = list(companions(strip(4488), require_one=True))
    report("rows 1 and 4 through 4488", covering, 14)
    assert all(centers(eight | first[0] | p) == ROWS for p in covering)

    # The last of the four is the only one disjoint from the eight.
    assert [p for p in first if not centers(p & eight)] == [first[-1]]
    fixed = eight | first[-1]
    assert len(fixed) == 32 and ROWS - centers(fixed) == {4}
    remaining = strip(5436)
    for r in centers(fixed):
        remaining[r].remove(0)
    partition = list(companions(remaining, require_one=False))
    report("row 4 alone through 5436", partition, 703)
    assert all(centers(p) == {4} for p in partition)
    distinct = [p for p in partition if not p & fixed]
    report("row 4 disjoint through 5436", distinct, 674)
    assert Counter(len(fixed | p) for p in partition) == {47: 29, 48: 674}
    assert min(map(radius, distinct)) == 1100
    for points in [eight, *closest, *first, *covering, *partition]:
        assert all(x in rows[r] for r, x in points)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
