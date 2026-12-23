"""Independently enumerate the four- through seven-entry three-sum exchanges.

    /usr/bin/time -l nice -n 19 python3 -B prime_thirteen_minimum_check.py

Each stdout record is the sorted one-based omitted rows, then sorted new primes.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import isqrt
from sys import stderr


LINE = tuple(14_933_623 + 30_030*i for i in range(13))
CENTER = LINE[6]
UNIT = 210
PERIOD = 143
MOD = PERIOD**2
ROWS = range(1, 14)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def moments(values):
    return sum(values), sum(x*x for x in values), sum(x**3 for x in values)


def valid(rows, inserted):
    if len(rows) != len(inserted) or not set(rows) <= set(ROWS):
        return False
    if len(set(rows)) != len(rows) or len(set(inserted)) != len(inserted):
        return False
    if not set(inserted).isdisjoint(LINE) or not all(map(prime, inserted)):
        return False
    changed = set(LINE).difference(LINE[i-1] for i in rows).union(inserted)
    return len(changed) == 13 and moments(changed) == moments(LINE)


def profiles(p, n, forbidden):
    permitted = [r for r in range(p) if r != forbidden]
    for values in combinations_with_replacement(permitted, n):
        if sum(values) % p == 0 and sum(x*x for x in values) % p == 0:
            if sum(x**3 for x in values) % p == 0:
                yield values


def check_unit(n):
    # Normalize the offset by the inverse of CENTER. A residue -1
    # would make the actual prime divisible by p. At 2 only 0 remains.
    for p in (2, 3, 5, 7):
        assert CENTER % p
        for values in profiles(p, n, p-1):
            if not any(values):
                continue
            a, = set(values)-{0}
            if p == 3:
                assert all((x**3-(x % p)**3) % 9 == 0 for x in range(9))
                assert sum(x**3 for x in values) % 9
            else:
                # 3ax²−2x³ has zero derivative at 0 and a. Thus the
                # p copies of a force a nonzero sum modulo p².
                assert values.count(a) == p
                for x in range(p*p):
                    if x % p in (0, a):
                        assert (3*a*x*x-2*x**3-(x % p)**3) % (p*p) == 0
                assert p*a**3 % (p*p)


def candidates():
    # For a largest absolute offset b, the remaining absolute cubes
    # sum to at least b³ and at most b times the remaining square sum.
    # Thus 2b² <= the total centered square sum.
    assert 30_030 == UNIT*PERIOD
    assert moments([(p-CENTER)//UNIT for p in LINE]) == (0, 182*MOD, 0)
    limit = isqrt(91*MOD)
    assert CENTER-UNIT*limit > 13
    columns = [[] for _ in range(PERIOD)]
    for y in range(-limit, limit+1):
        p = CENTER+UNIT*y
        if p not in LINE and prime(p):
            columns[y % PERIOD].append(y)
    return columns


def joint(n, columns):
    """Pair mod-11 and mod-13 multisets, ordering ties canonically."""
    first = list(profiles(11, n, -CENTER*pow(UNIT, -1, 11) % 11))
    for second in profiles(13, n, -CENTER*pow(UNIT, -1, 13) % 13):
        for perm in set(permutations(second)):
            for row in first:
                if any(row[i] == row[i-1] and perm[i] < perm[i-1] for i in range(1, n)):
                    continue
                # 78 and 66 project onto 11 and 13 respectively.
                classes = Counter((78*a+66*b) % PERIOD for a, b in zip(row, perm))
                if all(len(columns[r]) >= k for r, k in classes.items()):
                    yield classes


def search(n, columns):
    targets = defaultdict(list)
    for rows in combinations(ROWS, n):
        targets[moments([(i-7)*PERIOD for i in rows])].append(rows)
    stats = Counter()

    @lru_cache(maxsize=512)
    def partial(groups):
        # Keeping an entire repeated class in one group avoids overlapping
        # entries and counts every selection exactly once.
        choices = [combinations(columns[r], k) for r, k in groups]
        result = []
        for chunks in product(*choices):
            values = sum(chunks, ())
            _, square, cube = moments(values)
            result.append((square, cube, values))
        return result

    @lru_cache(maxsize=256)
    def pairs(r, s):
        # The square and cube modulo 143² fix two linear conditions
        # on the lifts from r,s mod 143. Keep every solution even when
        # the determinant 6rs(s-r) vanishes modulo either factor.
        table = defaultdict(list)
        for square, cube, values in partial(((r, 1), (s, 1))):
            table[square % MOD, cube % MOD].append((square, cube, values))
        return table

    result = []
    for classes in joint(n, columns):
        stats["profiles"] += 1
        # Every fillable profile has at least two singleton classes.
        # Reserve the two largest for the final two-variable system.
        singles = sorted((r for r, count in classes.items() if count == 1),
                         key=lambda r: len(columns[r]), reverse=True)
        assert len(singles) >= 2
        r, s = singles[:2]
        lookup = pairs(r, s).get
        del classes[r], classes[s]
        left, right = [], []
        for group in sorted(classes.items(), key=lambda item: -item[1]):
            side = min((left, right), key=lambda part: sum(k for _, k in part))
            side.append(group)
        first, second = partial(tuple(left)), partial(tuple(right))
        stats["prefixes"] += len(first)*len(second)
        for a, b, prefix in first:
            for c, d, suffix in second:
                square, cube = a+c, b+d
                matches = lookup((-square % MOD, -cube % MOD))
                if not matches:
                    continue
                for u, v, pair in matches:
                    stats["lifts"] += 1
                    ys = prefix+suffix+pair
                    key = sum(ys), square+u, cube+v
                    for rows in targets.get(key, ()):
                        inserted = tuple(sorted(CENTER+UNIT*y for y in ys))
                        assert valid(rows, inserted)
                        result.append((rows, inserted))
    assert len(result) == len(set(result))
    print(n, dict(stats), "exchanges", len(result), "omitted sets",
          len({rows for rows, _ in result}), file=stderr)
    return sorted(result)


def controls(columns):
    """Build the known symmetric six-entry witnesses by three opposite pairs."""
    offsets = {y for col in columns for y in col}
    witnesses = set()
    for rows in combinations(ROWS, 6):
        old = [(i-7)*PERIOD for i in rows]
        twice = old[0]+old[-1]
        if any(x+y != twice for x, y in zip(old, reversed(old))):
            continue
        halves = [(x, twice-x) for x in offsets if 2*x < twice and twice-x in offsets]
        target = sum(x*x for x in old)
        for parts in combinations(halves, 3):
            values = sum(parts, ())
            if sum(x*x for x in values) == target:
                primes = tuple(sorted(CENTER+UNIT*y for y in values))
                assert valid(rows, primes)
                witnesses.add((rows, primes))
    assert len(witnesses) == 9
    rows, primes = min(witnesses)
    substitute = next(CENTER+UNIT*y for y in sorted(offsets) if CENTER+UNIT*y not in primes)
    assert not valid(rows, (substitute, *primes[1:]))
    assert not valid(rows, (*primes[1:], primes[1]))
    return witnesses


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable search assertions")
    assert all(map(prime, LINE))
    columns = candidates()
    print("new prime positions", sum(map(len, columns)), file=stderr)
    known = controls(columns)
    for n in range(4, 8):
        check_unit(n)
        hits = search(n, columns)
        if n == 6:
            assert known <= set(hits)
        for rows, inserted in hits:
            print(*rows, *inserted)
