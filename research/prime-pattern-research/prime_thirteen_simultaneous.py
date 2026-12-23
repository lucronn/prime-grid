"""Maximum simultaneous equal-cube path pairs on the saved line."""

from bisect import bisect_right
from collections import Counter
from functools import cache
from itertools import combinations

from prime_thirteen_queens import FIRST, STEP, RANGE, paths, prime_row, rectangles
from prime_thirteen_queens_radius import board, report
from prime_thirteen_queens_sums import prime_paths, recover
from prime_thirteen_spacing import intersections

# Any used distance has both signs on at least two rows, so it is a multiple
# of six even if one lower endpoint is itself 2 or 3.
COUNT = (FIRST + 12*STEP - 2)//6
LIMIT = 910_860


def flags(row):
    """One byte per distance 6, 12, ... for prime positions on both sides."""
    live = prime_row(FIRST + (6+row)*STEP, COUNT)
    lower = int.from_bytes(live[:COUNT], "big")
    upper = int.from_bytes(live[COUNT+1:], "little")
    return lower & upper


def common_widths():
    masks = {i: flags(i) for i in RANGE if i}

    @cache
    def pool(rows):
        mask = masks[rows[0]]
        for row in rows[1:]:
            mask &= masks[row]
            if not mask:
                return ()
        live = mask.to_bytes(COUNT, "little")
        widths = []
        start = 0
        while (index := live.find(b"\x01", start)) != -1:
            start = index+1
            widths.append(6*start)
        return tuple(widths)
    return pool


def requirements(group):
    return tuple(tuple(sorted(set().union(*rows))) for rows in zip(*map(rectangles, group)))


def compatible(size):
    return {part for _, group in intersections(paths()) for part in combinations(group, size)}


def reduce_system(group, sizes):
    """Pivot on the largest pools first, leaving cheap columns to enumerate."""
    matrix = []
    for path in group:
        positions = [(path.index(j)-6, path.index(-j)-6) for j in range(1, 7)]
        for k in (1, 2):
            matrix.append([a**k - b**k for a, b in positions])
    pivots = []
    for j in sorted(range(6), key=sizes.__getitem__, reverse=True):
        start = len(pivots)
        index = next((i for i in range(start, len(matrix)) if matrix[i][j]), None)
        if index is None:
            continue
        matrix[index], matrix[start] = matrix[start], matrix[index]
        chosen = matrix[start]
        pivots.append(j)
        for i, row in enumerate(matrix):
            if i != start and row[j]:
                matrix[i] = [chosen[j]*x - row[j]*y for x, y in zip(row, chosen)]
    free = [j for j in range(6) if j not in pivots]
    return free, [(j, row[j], [(i, -row[i]) for i in free if row[i]])
                  for j, row in zip(pivots, matrix)]


def solve(group, pools):
    """Enumerate free coordinates and solve each pivot as soon as possible."""
    sizes = list(map(len, pools))
    if not all(sizes):
        return
    free, formulas = reduce_system(group, sizes)
    free.sort(key=sizes.__getitem__)
    steps = [[] for _ in free]
    for j, divisor, terms in formulas:
        assert terms  # A forced zero width would violate strict order.
        steps[max(free.index(i) for i, _ in terms)].append((j, divisor, terms))
    domains = list(map(set, pools))
    chosen = {}

    def assign(k):
        if k == len(free):
            yield tuple(chosen[j] for j in range(6))
            return
        j = free[k]
        lower = max((h for i, h in chosen.items() if i < j), default=0)
        upper = min((h for i, h in chosen.items() if i > j), default=6*COUNT+1)
        for h in pools[j][bisect_right(pools[j], lower):]:
            if h >= upper:
                break
            chosen[j] = h
            for col, divisor, terms in steps[k]:
                value, remainder = divmod(sum(chosen[i]*a for i, a in terms), divisor)
                if remainder or value not in domains[col]:
                    break
                if any((col-i)*(value-x) <= 0 for i, x in chosen.items()):
                    break
                chosen[col] = value
            else:
                yield from assign(k+1)
            del chosen[j]
            for col, _, _ in steps[k]:
                chosen.pop(col, None)

    yield from assign(0)


def upper_bound(pool):
    triples = compatible(3)
    layouts = Counter(map(requirements, triples))
    print("Compatible triples and layouts", len(triples), len(layouts))
    assert (len(triples), len(layouts)) == (330, 182)
    for group in triples:
        pools = [pool(rows) for rows in requirements(group)]
        assert next(solve(group, pools), None) is None
    print("Prime triples over the full range", 0)
    # For the four paths with shared row choices, three separate ratios
    # each allow prime widths, but those widths cannot occur in the right order.
    first = set(pool((-1, 1)))
    second = set(pool((-2, 2)))
    fourth = set(pool((-4, 4)))
    xs = [a for a in pool((-5, 5)) if 5*a in first]
    ys = [b for b in pool((-3, 3)) if 3*b//2 in second]
    zs = [d for d in pool((-6, 6)) if 3*d//2 in fourth]
    print("Four shared patterns, possible h1, h2 and h4", xs, ys, zs)
    assert (len(xs), len(ys), len(zs)) == (8, 2, 5)
    assert not any(a < b and 3*b//2 < d < 5*a < 3*d//2 for a in xs for b in ys for d in zs)


def shared_layout(group, pools):
    """Pairs of paths requiring exactly the same 24 side cells."""
    pos = [tuple(r.index(j)-6 for j in range(1, 7)) for r in group]
    assert all(all(i == -k for i, k in rows) for rows in map(rectangles, group))
    if tuple(map(abs, pos[0])) == (5, 3, 2, 6, 1, 4):
        # Each equation is U ± V ± W = 0. Any two force U, V or W to vanish.
        for a, b, c, d, e, f in pos:
            assert a == -5 and e == 1 and 2*b == -3*c and 2*d == -3*f
        for i, j, num, den in ((0, 4, 5, 1), (1, 2, 3, 2), (3, 5, 3, 2)):
            targets = set(pools[j])
            assert not any((h*num) % den == 0 and h*num//den in targets for h in pools[i])
        return

    # The seventh shared layout splits into two independent triples.
    assert set(pos) == {(-6, 1, -5, 2, -4, 3), (6, 1, 5, -2, -4, 3)}
    first, second, third, fourth, fifth, sixth = pools
    allowed_d, allowed_e = set(fourth), set(fifth)
    left = [(a, c, 3*a+5*c//2) for a in first for c in third
            if a < c and 3*a+5*c//2 in allowed_d]
    right = [(b, (b+3*f)//4, f) for b in second for f in sixth
             if b < f and (b+3*f) % 4 == 0 and (b+3*f)//4 in allowed_e]
    for a, c, d in left:
        for b, e, f in right:
            if a < b < c < d < e < f:
                yield a, b, c, d, e, f


def nearest(pool):
    line = tuple(FIRST+i*STEP for i in range(13))
    banned = {i*STEP for i in range(1, 13)} | {i*STEP//2 for i in range(1, 13)}
    pairs = compatible(2)
    assert len(pairs) == 227
    results = []
    shared = 0
    for group in pairs:
        # A pair of selected columns cannot differ by k row steps, 1 ≤ k ≤ 12.
        pools = [tuple(h for h in pool(rows) if h <= LIMIT and h not in banned)
                 for rows in requirements(group)]
        if rectangles(group[0]) == rectangles(group[1]):
            shared += 1
            solutions = shared_layout(group, pools)
        else:
            solutions = solve(group, pools)
        for widths in solutions:
            if len(board(line, widths)) == 169:
                results.append((widths[-1], widths, group))
    print("Compatible pairs, same row assignments, matches", len(pairs), shared, len(results))
    assert shared == 7
    return sorted(results)


def inspect(result):
    radius, widths, group = result
    unions = set()
    for r in group:
        report("Pair", [(radius, widths, r, True)])
        a, b, line = prime_paths(FIRST, STEP, r, widths)
        unions.add(frozenset(a+b)-{line[6]})
        assert all(sum(x**k for x in a) == sum(x**k for x in b) for k in range(1, 4))
    values, = unions
    counts = [recover(values, k) for k in (1, 2, 3, 0)]
    assert counts == [636, 4, 2, 4]
    print("Outer primes, partitions by sum, square, cube, sum and square", len(values), counts)
    # The two paths differ in six outer rows. Either six-row block
    # can exchange sides independently without changing the first three sums.
    for flip in (False, True):
        indices = [i for i, (j, k) in enumerate(zip(*group)) if j and (j != k) == flip]
        assert len(indices) == 6
        totals = [sum(a[i]**p for i in indices) for p in range(1, 4)]
        assert totals == [sum(b[i]**p for i in indices) for p in range(1, 4)]
        print("Six-row block, totals", [i+1 for i in indices], totals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    pool = common_widths()
    upper_bound(pool)
    first, = nearest(pool)
    assert first[0] == LIMIT
    inspect(first)
