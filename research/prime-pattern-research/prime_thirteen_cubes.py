"""Find distinct 16-prime subset-sum sets projected onto the original 13 rows."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import isqrt

from prime_line_13 import START, GAP, least_factor

ROWS = range(13)
HALF = GAP // 2 - 1


def value(site):
    r, x = site
    return START + r*GAP + x


def check(points):
    numbers = {value(v) for v in points}
    assert len(numbers) == len(points) == 16 and {r for r, x in points} == set(ROWS)
    for p in numbers:
        assert all(p % d for d in range(2, isqrt(p)+1))


def strip():
    low = START - HALF
    high = START + 12*GAP + HALF
    good = bytearray([1]) * (high-low+1)
    for p in range(2, isqrt(high)+1):
        first = -low % p
        good[first::p] = bytes(len(range(first, len(good), p)))
    return [{x for x in range(-HALF, HALF+1) if good[r*GAP+x+HALF]} for r in ROWS]


def extend(face, dr, dx):
    new = {(r+dr, x+dx) for r, x in face}
    if new & face:
        return None
    return face | new


def cube(origin, moves):
    face = {(0, origin)}
    for dr, dx in moves:
        face = extend(face, dr, dx)
        if not face:
            return None
    return tuple(sorted(face))


def projections():
    possible = []
    for rises in combinations_with_replacement(range(13), 4):
        if sum(rises) != 12:
            continue
        reachable = {0}
        for dr in rises:
            reachable |= {r+dr for r in reachable}
        if reachable == set(ROWS):
            possible.append(rises)
    assert possible == [(1, 2, 3, 6), (1, 2, 4, 5)]
    return possible


def nearest(sites, radius):
    """Fix the top and four single-move vertices. Check each face as it grows."""
    rows = [{x for x in entry if abs(x) <= radius} for entry in sites]
    found = {}

    def grow(face, moves, remaining):
        if not remaining:
            key = tuple(sorted(face))
            assert key not in found
            found[key] = moves
            return
        dr = remaining[0]
        for x in rows[dr]:
            dx = x-origin
            if any(u+dx not in rows[r+dr] for r, u in face):
                continue
            new = extend(face, dr, dx)
            if new:
                grow(new, moves+((dr, dx),), remaining[1:])

    for rises in projections():
        for origin in rows[0]:
            grow({(0, origin)}, (), rises)
    return found


def crop(sites):
    """Allow horizontal moves and every shape, even if some rows are missed."""
    points = {(r, x) for r in ROWS for x in sites[r] if abs(x) <= 6}
    assert len(points) == 35
    counts = Counter()
    shapes = {}

    def visit(face, moves):
        if len(face) >= 8:
            key = frozenset(face)
            assert key not in shapes
            shapes[key] = moves
            counts[len(face), sum(x == 0 for r, x in face)] += 1
        for dr, dx in directions:
            if moves and (dr, dx) <= moves[-1]:
                continue
            shifted = {(r+dr, x+dx) for r, x in face}
            if shifted <= points and not shifted & face:
                visit(face | shifted, moves+((dr, dx),))

    for r, x in points:
        directions = [(i-r, y-x) for i, y in points if (i, y) > (r, x)]
        visit({(r, x)}, ())
    print("35-prime crop (size, originals)", sorted(counts.items()))


def templates():
    """All possible level sets of size at least five have equal nonzero steps."""
    patterns = {}
    for rises in projections():
        for dx in product((-1, 0, 1), repeat=4):
            for x in range(-sum(max(h, 0) for h in dx), 1-sum(min(h, 0) for h in dx)):
                moves = tuple(zip(rises, dx, strict=True))
                points = cube(x, moves)
                if points and len(centers(points)) >= 5:
                    assert points not in patterns
                    patterns[points] = moves
    return patterns


def centers(points):
    return frozenset(r for r, x in points if x == 0)


def digest(found):
    return sha256(repr(sorted(found)).encode()).hexdigest()


def large(sites):
    patterns = templates()
    print("Templates by center count", Counter(len(centers(v)) for v in patterns))
    found = {}
    near = []
    for shape, moves in patterns.items():
        radius = max(abs(x) for r, x in shape)
        test = [(r, x) for r, x in shape if x]
        for h in range(2, HALF//radius+1, 2):
            bad = ((r, x*h) for r, x in test if x*h not in sites[r])
            first = next(bad, None)
            if first is None:
                actual = tuple((r, x*h) for r, x in shape)
                assert actual not in found
                found[actual] = tuple((r, dx*h) for r, dx in moves)
            elif len(test) == 10 and next(bad, None) is None:
                near.append((shape[0][1]*h, tuple((r, dx*h) for r, dx in moves), first))
    (x0, moves, bad_site), = near
    assert all((least_factor(value(p)) == value(p)) == (p != bad_site) for p in cube(x0, moves))
    print("Only 15 of 16 with six originals", x0, moves, bad_site, value(bad_site), least_factor(value(bad_site)))
    return found


def report(found, covers=False):
    for points in sorted(found, key=lambda p: max(abs(x) for r, x in p)):
        check(points)
        print("Radius, origin, moves, centers", max(abs(x) for r, x in points),
              points[0], found[points], sorted(centers(points)))
    if not covers:
        return
    for k in range(2, len(found)+1):
        covers = [group for group in combinations(found, k)
                  if frozenset.union(*(centers(p) for p in group)) == set(ROWS)]
        if covers:
            print("Minimum cover using >=5 centers, ties", k, len(covers))
            break
    print("Missing", sorted(set(ROWS).difference(*map(centers, found))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    sites = strip()
    crop(sites)
    local = nearest(sites, 400)
    report(local)
    print("Through 238", digest([p for p in local if max(abs(x) for r, x in p) <= 238]))
    high = large(sites)
    report(high, covers=True)
    for n in (6, 8):
        print(n, "centers", digest([p for p in high if len(centers(p)) == n]))
