"""Exhaust all proper, noncollinear progressions on the 596 saved grids."""
from collections import Counter, defaultdict
from itertools import combinations
from math import prod

from flint import fmpz

from prime_thirteen_directions import FIRST, STEP, windows

SAVED = (FIRST, STEP)
REPEAT = 5_141_592_503


def sites(first, step):
    return sorted(n for i in range(13) for x in range(-6, 7)
                  if fmpz(n := first + step*i + x).is_prime())


def vector(increment, step):
    # Every difference has horizontal component of absolute value <= 12.
    down = (increment + step//2)//step
    return down, increment-down*step


def straight(moves, step):
    y, x = vector(moves[0][0], step)
    return all(y*b == x*a for a, b in (vector(d, step) for d, _ in moves[1:]))


def boxes(primes, step):
    """Grow copies in increasing order of positive increment, allowing any radix."""
    allowed = set(primes)
    assert len(allowed) == len(primes)
    for base in primes:
        options = [n-base for n in primes if n > base]

        def extend(values, moves, start):
            # The farthest point must be able to take the next step too.
            far = max(values)
            for i in range(start, len(options)):
                delta = options[i]
                if far+delta > primes[-1]:
                    break
                if far+delta not in allowed or base+delta in values:
                    continue
                enlarged = values
                radix = 1
                while True:
                    copy = {n+radix*delta for n in values}
                    if not copy <= allowed or not copy.isdisjoint(enlarged):
                        break
                    enlarged = enlarged | copy
                    radix += 1
                    formula = moves+((delta, radix),)
                    assert len(enlarged) == prod(m for _, m in formula)
                    if not straight(formula, step):
                        yield tuple(sorted(enlarged)), formula
                    if 2*len(enlarged) <= len(primes):
                        yield from extend(enlarged, formula, i+1)

        yield from extend({base}, (), 0)


def control():
    primes = sorted(REPEAT+i*STEP+k*(4*STEP-4)
                    for i in (0,1,2,3,5,6,7,8) for k in (0,1))
    assert len(set(primes)) == 16 and all(fmpz(n).is_prime() for n in primes)
    records = sorted((REPEAT, STEP, values, formula) for values, formula in boxes(primes, STEP)
                     if len(values) >= 12)
    formulas = {formula for _, _, values, formula in records if len(values) == 16}
    assert tuple((x, 2) for x in (STEP, 2*STEP, 4*STEP-4, 5*STEP)) in formulas
    print("16-prime control", sorted(formulas))
    return records


def reflection(rows):
    """Maximum number of disjoint row pairs with the same midpoint."""
    return max(Counter(a+b for a,b in combinations(rows, 2)).values(), default=0)


def bound(primes, first, step, counts):
    columns = {x:set() for x in range(-6, 7, 2)}
    for n in primes:
        r,x = vector(n-first, step)
        columns[x].add(r)
    for x,rows in columns.items():
        if not x or not rows:
            continue
        assert len(rows) <= 9 and reflection(rows) <= 3
        assert not any(set(range(r, r+7*d, d)) <= rows for r in rows for d in (1,2))
        counts["side", reflection(rows)] += 1
    # Two nonvertical moves require a translated vertical shape across
    # the two extremes or across a side-to-side pair six columns apart.
    for x,y in ((-6,6), (-4,2), (-2,4)):
        if not columns[x] or not columns[y]:
            continue
        best = max(reflection(columns[x] & {r+j for r in columns[y]}) for j in range(-12,13))
        assert best <= 1
        counts["edges" if y-x==12 else "side pair", best] += 1


def coverage(records):
    supports = defaultdict(set)
    profiles = Counter()
    for a,d,v in {row[:3] for row in records}:
        columns = Counter(vector(n-a, d)[1] for n in v)
        profiles[tuple(sorted(columns.values()))] += 1
        supports[a,d].add(frozenset((n-a)//d for n in v if (n-a)%d == 0))
    print("Column profiles", sorted(profiles.items()))
    print("All prime sets after merging repeated windows", len({v for _,_,v,_ in records}))
    counts = Counter()
    for key, choices in supports.items():
        if len(frozenset().union(*choices)) != 13:
            continue
        for size in range(1, len(choices)+1):
            covers = [group for group in combinations(choices, size)
                      if len(frozenset().union(*group)) == 13]
            if covers:
                counts[size] += 1
                if key == SAVED:
                    shifts = sorted(sorted(min(rows)-1 for rows in group) for group in covers)
                    assert shifts == [[-1,1,4], [-1,2,4]]
                    print("Original minimum covers", shifts)
                break
    print("Minimum counts to cover 13 centers", sorted(counts.items()))
    original = supports[SAVED]
    assert len(original) == 6 and all(len(rows) == 6 for rows in original)
    minima = []
    multiplicities = Counter()
    for size in range(7):
        reached = []
        for group in combinations(original, size):
            tally = Counter(r for rows in group for r in rows)
            reached.append(len(tally))
            if len(tally) == 13:
                shifts = frozenset(min(rows)-1 for rows in group)
                peak = max(tally.values())
                multiplicities[size, peak] += 1
                assert peak >= 3
                if not any(subset <= shifts for subset in minima):
                    minima.append(shifts)
                    print("Irredundant shifts, peak, rows", sorted(shifts), peak,
                          sorted(r+1 for r,n in tally.items() if n==peak))
                if 1 not in shifts and 2 not in shifts:
                    assert tally[6] == 4 and size == 4
        if size == 2:
            assert max(reached) == 11
        print("Shift count, coverage distribution", size, sorted(Counter(reached).items()))
    print("Full covers by size and peak", sorted(multiplicities.items()))
    assert sorted(sorted(h) for h in minima) == [[-1,0,3,4], [-1,1,4], [-1,2,4]]


def census():
    records = set()
    by_size = Counter()
    by_rank = defaultdict(Counter)
    saved = Counter()
    checks = Counter()
    for first, step in windows():
        primes = sites(first, step)
        assert all(first+i*step in primes for i in range(13))
        bound(primes, first, step, checks)
        found = defaultdict(list)
        for values, formula in boxes(primes, step):
            found[values].append(formula)
            by_rank[len(formula)][len(values)] += 1
            if len(values) >= 12:
                records.add((first, step, values, formula))
        by_size[max(map(len, found), default=0)] += 1
        if (first, step) == SAVED:
            for values, formulas in found.items():
                saved[len(values)] += 1
                if len(values) >= 12:
                    print("Saved", [vector(n-first, step) for n in values], formulas)
            print("Saved sets by size", sorted(saved.items()))
    assert by_size.total() == 596
    print("Maximal sizes by window", sorted(by_size.items()))
    for rank, counts in sorted(by_rank.items()):
        print("Formula count at rank", rank, sorted(counts.items()))
    print("At least twelve, distinct sets and formulas", len({r[:3] for r in records}), len(records))
    print("Symmetric pairs for the bound", sorted(checks.items()))
    coverage(records)
    return records


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    import prime_thirteen_boxes_check as independent
    assert control() == independent.control()
    assert sorted(census()) == independent.check()
    print("All sets and formulas agree")
