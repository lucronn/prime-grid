"""Check both forced breaks and find the smallest locally possible certificates."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, prod

from flint import fmpz

from prime_thirteen_directions import ROWS, STEP, windows
from prime_thirteen_rotation import AXIS, marks
from structure import primes_through

PERIOD = 17 * 19
ENDS = (-1, 13)
EXAMPLE = (173_191_091, 22_912_890)
SIDES = (-6, -4, -2, 2, 4, 6)


def forced(sites, step):
    """Find all primes forcing a multiple just before or after rows 0 to 12."""
    ends = [[], []]
    for p in primes_through(len(sites)+1):
        if step % p == 0:
            continue
        missing = set(range(p)) - {v % p for v in sites}
        assert missing
        for i, row in enumerate(ENDS):
            if missing == {row*step % p}:
                ends[i].append(p)
    return tuple(map(tuple, ends))


def real_lines():
    census = Counter()
    for first, step in windows():
        offsets = {k + 6*step for k in marks(first + 6*step, step)}
        ends = forced(offsets, step)
        census[ends] += 1
        if not all(ends):
            continue
        assert (first, step) == EXAMPLE and ends == ((19,), (17,))
        side = sorted(k for k in offsets if k % step)
        center = {r*step for r in ROWS}
        # Independently choose one side prime for each missing start
        # residue at the two divisors. Every minimum witness is such a union.
        groups = []
        for p, target in ((17, 13), (19, -1)):
            for r in range(13, p):
                if r != target % p:
                    groups.append([k for k in side if (k-r*step) % p == 0])
        covers = {frozenset(choices) for choices in product(*groups)}
        size = min(map(len, covers))
        best = [choice for choice in covers if len(choice) == size]
        assert size == 7 and len(best) == 4
        print("First center, step, primes, before and after, witness size and count",
              first, step, len(offsets), ends, size, len(best))
        for choice in best:
            assert forced(center | choice, step) == ends
            assert all(not all(forced(center | (choice-{k}), step)) for k in choice)
            rows = [(k+6)//step for k in sorted(choice)]
            print("Witness (row from 1, offset)",
                  [(r+1, k-r*step) for r, k in zip(rows, sorted(choice), strict=True)])
    assert census.total() == 596 and sum(n for ends, n in census.items() if all(ends)) == 1
    print("Forcing divisors (before, after)", sorted(census.items()))


def five_marks():
    """Assign each of the five distinct rows required at 19 to a side pixel."""
    results = defaultdict(set)
    for m in range(1, PERIOD):
        if gcd(m, PERIOD) != 1:
            continue
        step = STEP*m
        for end19, end17 in (ENDS, ENDS[::-1]):
            needed = set(range(13, 17)) - {end17 % 17}
            choices = {r: [] for r in range(13, 19) if r != end19 % 19}
            for row, x in product(ROWS, SIDES):
                a = (row + x * pow(step, -1, 19)) % 19
                b = (row + x * pow(step, -1, 17)) % 17
                if a in choices and b != end17 % 17:
                    choices[a].append((row, x, b))
            for assigned in product(*choices.values()):
                if not needed <= {b for row, x, b in assigned}:
                    continue
                columns = {0} | {x for row, x, b in assigned}
                if any(len({x % p for x in columns}) == p for p in primes_through(13)):
                    continue
                shape = tuple(sorted((row, x) for row, x, b in assigned))
                results[m].add(shape)
    return results


def check(results):
    column_counts = Counter()
    one_column = set()
    for m, shapes in results.items():
        step = STEP * m
        for shape in shapes:
            columns = {x for r, x in shape}
            column_counts[len(columns)] += 1
            if len(columns) == 1:
                one_column.add((m, shape))
            sites = {r*step for r in ROWS} | {r*step+x for r, x in shape}
            assert len(sites) == 18
            assert all(len({v % p for v in sites}) < p for p in primes_through(19))
            assert all(forced(sites, step))
            assert tuple(sorted((12-r, x) for r, x in shape)) in results[PERIOD-m]
    print("Classes, shapes with class, by number of side columns", len(results), column_counts.total(),
          sorted(column_counts.items()))
    assert len(results) == 140 and len(results[1]) == 32
    assert column_counts == {1: 108, 2: 1928, 3: 3736, 4: 912}
    assert len({m for m, shape in one_column}) == 54
    print("Step 30030", len(results.get(1, set())), sorted(results.get(1, set()))[:6])
    print("Single column", len(one_column), "classes", len({m for m, shape in one_column}),
          "first examples", sorted(one_column)[:5])
    # Direct reverse search restricted to one column. The five missing
    # row residues at 19 form a single interval, so the marks are consecutive.
    check_single = set()
    for m in range(1, PERIOD):
        step = STEP*m
        for x, start in product(SIDES, range(9)):
            shape = tuple((r, x) for r in range(start, start+5))
            sites = {r*step for r in ROWS} | {r*step+x for r, x in shape}
            residues = [{v % p for v in sites} for p in (17, 19)]
            if not all(len(s) == p-1 for s, p in zip(residues, (17, 19), strict=True)):
                continue
            if all(any(r*step % p not in s for s, p in zip(residues, (17, 19), strict=True)) for r in ENDS):
                check_single.add((m, shape))
    assert check_single == one_column
    examples = [(min(results), min(results[min(results)])), min(one_column)]
    for m, shape in examples:
        step = STEP*m
        sites = {r*step for r in ROWS} | {r*step+x for r, x in shape}
        end_primes = forced(sites, step)
        # Check starts a = 17, 19 and the possible preceding prime exceptions.
        for first in (17, 19, step+17, step+19):
            assert any(not fmpz(first+k).is_prime() for k in sites)
        modulus = prod(primes_through(19))
        first = next(a for a in range(1, modulus, 2) if all(gcd(a+k, modulus) == 1 for k in sites))
        print("Example multiplier, shape, divisors, local witness", m, shape, end_primes, first, modulus)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    real_lines()
    check(five_marks())
