"""Cross-column triples in 596 prime squares and local limits on the saved line."""

from collections import Counter
from csv import DictReader
from itertools import combinations
from math import comb, isqrt, prod
from pathlib import Path

from prime_thirteen_holdout_check import prime
from structure import primes_through

STEP = 30_030
FIRST = 14_933_623
SECOND = 193_152_983
ROWS = range(13)
COLUMNS = range(-6, 7)
CORNERS = {(r, x) for r in (0, 12) for x in (-6, 6)}
EDGES = {(r, x) for r in ROWS for x in (-6, 6)}
L_SHAPE = {(6, 4), (7, 4), (8, 4), (8, 6)}


def windows():
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as source:
        for line in DictReader(source):
            length, first, step, last = map(int, line.values())
            assert first + (length-1)*step == last <= 536_838_145
            assert first > 23 and step % STEP == 0
            for i in range(length-12):
                yield first + i*step, step


def triples(edges):
    """Use the midpoint row and signed vertical rise per half-width."""
    left = [r for r, x in edges if x == -6]
    right = [r for r, x in edges if x == 6]
    return {((l+r)//2, (r-l)//2) for l in left for r in right if (r-l) % 2 == 0}


def directions(edges):
    return {k for _, k in triples(edges)}


def minimum_patterns():
    # Seven edge cells give at most 3*4 pairs. Both extreme slopes need all corners.
    patterns = []
    for extra in combinations(sorted(EDGES - CORNERS), 4):
        shape = CORNERS.union(extra)
        if directions(shape) == set(COLUMNS):
            patterns.append(shape)
    assert len(patterns) == 4
    for shape in patterns:
        offsets = {STEP*r for r in ROWS} | {STEP*r+x for r, x in shape}
        # Any prime larger than 21 has a missing residue by cardinality.
        choices = [p - len({v % p for v in offsets}) for p in primes_through(21)]
        assert len(offsets) == 21 and prod(choices) == 10240
        print("Eight edge marks", sorted(shape), "allowed starts modulo 9699690", prod(choices))


def check_geometry(sites, a, d, progressions):
    # Enumerate pairs with an actual prime midpoint independently of the edge rule.
    numbers = {a+r*d+x for r, x in sites}
    actual = {(x, (x+y)//2, y) for x, y in combinations(sorted(numbers), 2)
              if (y-x) % d and (x+y)//2 in numbers}
    expected = {(a+m*d-abs(k*d+6), a+m*d, a+m*d+abs(k*d+6)) for m, k in progressions}
    assert actual == expected
    by_row = [{c for r, c in sites if r == i} for i in ROWS]
    by_col = [{r for r, c in sites if c == i} for i in COLUMNS]
    row_count = sum(comb(len(x & y), 2) for x, y in combinations(by_row, 2))
    col_count = sum(comb(len(x & y), 2) for x, y in combinations(by_col, 2))
    assert row_count == col_count
    return row_count


def extensions(neighbors, extra):
    """Return locally admissible numbers of extra rows preceding the first."""
    primes = primes_through(13+extra+len(neighbors))
    possible = []
    for before in range(extra+1):
        offsets = {r*STEP for r in range(-before, 13+extra-before)}
        offsets.update(r*STEP+x for r, x in neighbors)
        if all(len({v % p for v in offsets}) < p for p in primes):
            possible.append(before)
    return possible


def compare_quartets(sides):
    """Count spacing classes where 13 is locally possible but 16 is blocked."""
    # For each absent center row t, bit m records whether the given side
    # pixel coincides with t modulo p at step 30030*m.
    masks = {}
    for p in (17, 19):
        for t in range(13, p):
            for r, x in sides:
                masks[p, t, (r, x)] = sum(1 << m for m in range(323)
                                          if ((r-t)*STEP*m + x) % p == 0)
    counts = Counter()
    for group in combinations(sides, 4):
        def covered(p, t):
            mask = 0
            for cell in group:
                mask |= masks[p, t, cell]
            return mask

        # Exclude cases where the four marks already preclude the original
        # 13 rows at 17. A 17-site shape cannot exhaust the residues at 19.
        all_classes = (1 << 323)-1
        already_blocked = all_classes
        for t in range(13, 17):
            already_blocked &= covered(17, t)
        blocked = all_classes ^ already_blocked
        for t in range(13, 17):
            blocked &= covered(17, t) | (covered(19, t) & covered(19, t+1) & covered(19, t+2))
        counts[blocked.bit_count()] += 1
        if blocked.bit_count() >= 4:
            assert any((r+1, x) in group and (r+2, x) in group for r, x in group)
        if blocked.bit_count() == 5 or set(group) == L_SHAPE:
            print("Quartet and excluded classes", group, [m for m in range(323) if blocked >> m & 1])
    assert counts == {0: 7087, 1: 151, 2: 55, 3: 13, 4: 7, 5: 2}
    print("Excluded classes per quartet", sorted(counts.items()))


def check_saved(sites):
    sides = sorted((r, x) for r, x in sites if x)
    assert len(sides) == 22 and L_SHAPE <= sites
    assert 17+4*STEP == 19*6323 and 19+STEP == 151*199
    for p in (17, 19):
        assert all((r+x*pow(STEP, -1, p)) % p < 13 for r, x in CORNERS)
    assert all(extensions(group, 3) for group in combinations(sides, 3))
    shortest = [set(group) for group in combinations(sides, 4) if not extensions(group, 3)]
    assert len(shortest) == 2 and L_SHAPE in shortest
    assert (L_SHAPE - {(8, 6)}) | {(9, -2)} in shortest
    assert extensions(L_SHAPE, 2) == [1, 2]
    assert extensions(L_SHAPE | {(10, -6)}, 2) == [2]
    assert [extensions(sides, k) for k in (1, 2, 3)] == [[0, 1], [2], []]
    compare_quartets(sides)
    print("Minimal obstructions to a 16-term center", [sorted(group) for group in shortest])
    print("Full picture with 15 center primes requires two extra rows before the line")


def spacing_classes():
    """Classify row steps that make the L incompatible with all four extensions."""
    blocked = {}
    for p in (17, 19):
        for m in range(p):
            step = m*STEP % p
            side_rows = set()
            if step:
                side_rows = {(r + x*pow(step, -1, p)) % p for r, x in L_SHAPE}
            blocked[p, m] = {j for j in range(4)
                             if set(range(16-j, p-j)) <= side_rows}
        threshold = 3 if p == 17 else 1
        print("Most placements blocked modulo", p,
              {m: sorted(blocked[p, m]) for m in range(p) if len(blocked[p, m]) >= threshold})

    excluded = []
    for m in range(17*19):
        d = STEP*m
        ruled_out = blocked[17, m % 17] | blocked[19, m % 19]
        # Independent check in the original integer coordinates with each
        # possible first residue, including steps divisible by 17 or 19.
        direct = set()
        for j in range(4):
            values = [r*d for r in range(-j, 16-j)] + [r*d+x for r, x in L_SHAPE]
            for p in (17, 19):
                if all(any((a+v) % p == 0 for v in values) for a in range(p)):
                    direct.add(j)
        assert direct == ruled_out
        if len(ruled_out) == 4:
            excluded.append(m)
            # If the first of 16 equals 17 or 19, the other prime hits a later term.
            assert any((17+i*d) % 19 == 0 for i in range(1, 16))
            assert any((19+i*d) % 17 == 0 for i in range(1, 16))
    assert excluded == [1, 50, 130]
    print("Excluded multipliers modulo 323", excluded)


def main():
    minimum_patterns()
    spacing_classes()
    divisors = primes_through(isqrt(536_838_145+6))
    corners = Counter()
    slopes, rectangles, elbows = [], [], []
    one_away = {}
    for a, d in windows():
        sites = set()
        for r in ROWS:
            for x in COLUMNS:
                n = a+r*d+x
                by_division = True
                for p in divisors:
                    if p*p > n:
                        break
                    if n % p == 0:
                        by_division = False
                        break
                assert prime(n) == by_division
                if by_division:
                    sites.add((r, x))
        assert all((r, 0) in sites for r in ROWS)
        if a == FIRST and d == STEP:
            check_saved(sites)
        for shift in range(-6, 5):
            if all((r+shift, x) in sites for r, x in L_SHAPE):
                elbows.append((a, d, shift))
        edge = sites & EDGES
        corners[len(edge & CORNERS)] += 1
        progressions = triples(edge)
        gaps = set(COLUMNS) - directions(edge)
        assert gaps
        slopes.append((13-len(gaps), a, d))
        rectangles.append((check_geometry(sites, a, d, progressions), a, d))
        if len(CORNERS - edge) <= 1:
            fixes = sorted(cell for cell in EDGES - edge
                           if directions(edge | {cell}) == set(COLUMNS))
            if fixes:
                one_away[a, d] = fixes
                print("First, step, triples, horizontal, missing, possible fixes",
                      a, d, len(progressions), sum(k == 0 for _, k in progressions),
                      sorted(gaps), fixes)
    assert one_away == {(FIRST, STEP): [(4, 6)],
                        (SECOND, 15_825_810): [(6, -6), (6, 6), (8, 6), (9, 6), (10, 6)]}
    assert FIRST + 4*STEP + 6 == 53*439*647
    assert elbows == [(FIRST, STEP, 0)]
    assert len(slopes) == 596 and corners == {0: 352, 1: 173, 2: 59, 3: 10, 4: 2}
    assert max(rectangles) == (59, FIRST, STEP)
    print("Corner counts", sorted(corners.items()))
    print("Most directions", sorted(slopes, reverse=True)[:3])
    print("Most rectangles", sorted(rectangles, reverse=True)[:3])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
