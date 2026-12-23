"""Check the 13-prime line when any column has five or more entries."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import prod
from pathlib import Path
from subprocess import run
from sys import argv

from prime_thirteen_four import CENTER, LIMIT, LINE, ORIGINAL, UNIT, marginals, prime, sums
from prime_thirteen_powers import balanced, bounded_counts, solve


def seven():
    target = sums(ORIGINAL, 4)
    assert target[3] % 49 == 21
    found = set()
    for first in bounded_counts(6, 13):
        counts = first+(13-sum(first),)
        terms = [r for r, n in enumerate(counts) for _ in range(n)]
        if any((s-t) % 7 for s, t in zip(sums(terms, 4), target, strict=True)):
            continue
        nonzero = set(terms)-{0}
        if not nonzero:
            continue
        if len(nonzero) == 1:
            a, = nonzero
            assert (sum(4*a*y**3-3*y**4 for y in terms)+3*target[3]) % 49
            continue
        found.add(counts)
    expected = {(1, 2, 2, 2, 2, 2, 2)}
    for i in range(7):
        expected.add(tuple(int(j != 0)+7*(i == j) for j in range(7)))
    assert found == expected
    print("Necessary histograms modulo 7", sorted(found))


def check_solution(values, allowed):
    assert tuple(sorted(set(values))) == values and len(values) == 13
    assert set(values) <= set(allowed)
    assert sums(tuple(CENTER+UNIT*y for y in values), 4) == sums(LINE, 4)


def one_column(allowed, p, other_rows):
    """Restrict the opposite histogram, then match four exact moments."""
    q = 143//p
    groups = defaultdict(list)
    for y in allowed:
        if not y % p:
            groups[y % q].append(y)
    halves = volume = fillable = 0
    found = []
    for row in other_rows:
        blocks = [list(combinations(groups[r], count)) for r, count in Counter(row).items()]
        if not all(blocks):
            continue
        fillable += 1
        volume += prod(map(len, blocks))
        halves += sum(prod(map(len, side)) for side in balanced(blocks))
        for sol in solve(blocks, sums(ORIGINAL, 4)):
            check_solution(sol, allowed)
            found.append(sol)
    print("One column", p, sum(map(len, groups.values())), fillable, volume, halves, found)
    return sorted(found)


def test(exe, allowed, tasks):
    rows = [" ".join(map(str, (len(allowed), *allowed)))]
    for p, row in tasks:
        counts = Counter(row)
        r = max(counts, key=counts.get)
        assert 5 <= counts[r] <= 8
        rows.append(" ".join(map(str, (p, r, *(counts[i] for i in range(p))))))
    proc = run([exe], input="\n".join(rows)+"\n", text=True, capture_output=True, check=True)
    totals = defaultdict(lambda: [0]*5)
    found = []
    processed = 0
    for line in proc.stdout.splitlines():
        first, *rest = line.split()
        if first == "solution":
            values = tuple(map(int, rest))
            check_solution(values, allowed)
            found.append(values)
            continue
        p, r, n, *stats = map(int, [first, *rest])
        current, row = tasks[processed]
        assert p == current and row.count(r) == n
        processed += 1
        for j, number in enumerate([1, *stats]):
            totals[p, n][j] += number
    assert processed == len(tasks)
    print("p, height, patterns, halves, modular, Gram, exact")
    for key, stats in sorted(totals.items()):
        print(*key, *stats)
    return sorted(found)


def survivor_shapes(remaining):
    """Verify the forced 13-column shapes and their two-point spacings."""
    p = 13
    blocked = -CENTER*pow(UNIT, -1, p) % p
    assert blocked == 5
    squares = {x*x % p for x in range(1, p)}
    shapes = set()
    for pivot in range(p):
        if pivot == blocked:
            continue
        two = [x for x in range(p) if x != pivot and
               ((x-pivot) % p in squares) != ((blocked-pivot) % p in squares)]
        assert len(two) == 6
        row = tuple(sorted([pivot] + two + two))
        shapes.add(row)
        print("Singleton, pairs", pivot, two)
    assert shapes == set(remaining[13])
    for p, rows in remaining.items():
        print("p, patterns, height, center count, occupied", p, len(rows),
              Counter(max(Counter(row).values()) for row in rows),
              Counter(row.count(0) for row in rows), Counter(len(set(row)) for row in rows))
    assert {sum(pow(CENTER+UNIT*y, 5, 11) for y in row) % 11
            for row in remaining[11]} == {1, 3, 5, 10}
    assert sum(pow(v, 5, 11) for v in LINE) % 11 == 2
    for row in shapes:
        raw = sorted((CENTER+UNIT*y) % p for y in row)
        t, = [x for x in raw if raw.count(x) == 1]
        normalized = sorted(x*pow(t, -1, p) % p for x in raw)
        assert normalized == [1, 3, 3, 6, 6, 7, 7, 8, 8, 9, 9, 12, 12]
        assert prod(raw) % p == 4*t % p
        assert [sum(pow(x, k, p) for x in raw) % p for k in (5, 6, 7)] == [
            0, pow(t, 6, p), 7*pow(t, 7, p) % p]
        gaps = [0]*7
        for x, y in combinations(raw, 2):
            gaps[min(y-x, p-y+x)] += 1
        assert gaps == [6]+[12]*6
        counts = Counter(raw)
        assert [sum(counts[x]*counts[(x+d) % p] for x in counts)
                for d in range(p)] == [25]+[12]*12
    print("Folded gaps 0 to 6 on every remaining shape", gaps)
    print("Joint histograms with zero or one original", joint(remaining))


@cache
def assignments(rows, cols):
    """Count labeled nonnegative tables by filling one row at a time."""
    if not rows:
        return int(not cols)
    total = 0
    for parts in product(*(range(c+1) for c in cols)):
        if sum(parts) == rows[0]:
            rest = tuple(sorted(c-x for c, x in zip(cols, parts, strict=True) if c>x))
            total += assignments(rows[1:], rest)
    return total


def joint(remaining):
    # Fix the (0,0) cell first. Other columns of equal height have
    # equal subproblem costs, but are counted with their labels.
    def counts(row):
        h = Counter(row)
        zeros = h.pop(0, 0)
        return zeros, tuple(sorted(h.values()))

    ways = [0, 0]
    for a, b in product(remaining[11], remaining[13]):
        m, rows = counts(a)
        n, cols = counts(b)
        for k in range(min(1, m, n)+1):
            for allocation in product(*(range(c+1) for c in cols)):
                if sum(allocation) != m-k:
                    continue
                rest = [c-x for c, x in zip(cols, allocation, strict=True) if c>x]
                if n>k:
                    rest.append(n-k)
                ways[k] += assignments(rows, tuple(sorted(rest)))
    return ways


def main():
    exe = Path(argv[1]).resolve()
    primes = [y for y in range(-LIMIT, LIMIT+1) if prime(CENTER+UNIT*y)]
    assert len(primes) == 543
    rows = dict(zip([11, 13], marginals(), strict=True))
    seven()
    control = sorted(primes+[22, 770])
    planted = (-858, -715, -572, -429, -286, -143, 22, 88, 363, 429, 495, 770, 836)
    assert one_column(control, 11, rows[13]) == sorted([ORIGINAL, planted])
    check_row = tuple(sorted(y % 13 for y in planted))
    assert check_row in rows[13]
    assert test(exe, control, [(13, check_row)]) == [planted]

    remaining = {}
    for p in rows:
        assert one_column(primes, p, rows[143//p]) == [ORIGINAL]
        by_height = defaultdict(list)
        for row in rows[p]:
            by_height[max(Counter(row).values())].append(row)
        assert by_height[13] == [(0,)*13]
        remaining[p] = []
        for height, group in sorted(by_height.items(), reverse=True):
            if 5 <= height < 13:
                assert not test(exe, primes, [(p, row) for row in group])
            if height < 5:
                remaining[p].extend(group)
        assert len(remaining[p]) == {11: 27, 13: 12}[p]
    survivor_shapes(remaining)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification")
    main()
