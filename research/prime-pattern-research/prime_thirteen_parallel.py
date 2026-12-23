"""How many full length-13 prime columns can fit into 13 consecutive columns?"""

import csv
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

from flint import fmpz

from prime_line_13 import START, GAP
from structure import primes_through

LIMIT = 536_838_145
ROWS = range(13)
GRID_STEPS = (LIMIT - 13) // (12 * GAP)
PRIMES = primes_through(65)


def allowed_starts(columns, step, p):
    """A permitted residue for the leftmost number avoids p at all marked sites."""
    return set(range(p)) - {(-i * step - x) % p for x in columns for i in ROWS}


def empty_arc(columns, step, p):
    """Independently rotate blocked row indices on the p-cycle."""
    if not step:
        return len({x % p for x in columns}) < p
    inverse = pow(step, -1, p)
    points = sorted({x * inverse % p for x in columns})
    gaps = [b - a for a, b in zip(points, points[1:])]
    return max([p + points[0] - points[-1], *gaps]) > 13


def rules(columns):
    filters = {}
    for p in PRIMES:
        if p > len(columns) * 13:
            break
        possible = {d for d in range(p) if allowed_starts(columns, d, p)}
        assert possible == {d for d in range(p) if empty_arc(columns, d, p)}
        if not possible:
            return None
        if len(possible) != p:
            filters[p] = possible
    return filters


def witness(columns, step):
    """Chinese remainder witness, checked directly on every marked cell."""
    a, period = 0, 1
    for p in PRIMES:
        if p > len(columns) * 13:
            break
        first = min(allowed_starts(columns, step, p))
        a += ((first - a) * pow(period, -1, p) % p) * period
        period *= p
    assert all(gcd(a + step * i + x, period) == 1 for x in columns for i in ROWS)
    return a


def column_bounds():
    print("Available step multipliers", GRID_STEPS)
    largest = 0
    for size in range(2, 6):
        hits = defaultdict(list)
        centers = Counter()
        first = []
        for rest in combinations(range(2, 13, 2), size - 1):
            columns = (0, *rest)
            filters = rules(columns)
            if filters is None:
                continue
            mandatory = prod(p for p, values in filters.items() if values == {0})
            assert mandatory % GAP == 0
            stride = mandatory // GAP
            m = stride
            start = None
            while m <= GRID_STEPS or start is None:
                step = GAP * m
                if all(step % p in permitted for p, permitted in filters.items()):
                    if start is None:
                        start = step
                        first.append((step, columns))
                    if m <= GRID_STEPS:
                        hits[step].append(columns)
                        centers[step] += sum(6 - left in columns for left in range(13 - columns[-1]))
                m += stride
            if size == 5:
                share = prod(Fraction(len(values), p) for p, values in filters.items() if p > 13)
                print("Five-column shape, forced divisor, fraction of multiples", columns, mandatory, share)
        smallest = min(first)[0]
        winners = [columns for step, columns in first if step == smallest]
        largest = max(largest, smallest)
        centered = [d for d, count in centers.items() if count]
        print("Columns, first step, shapes", size, smallest, winners)
        print("Steps, normalized, placed", len(hits), sum(map(len, hits.values())),
              sum(13 - shape[-1] for shapes in hits.values() for shape in shapes))
        print("Centered steps, placements, first", len(centered), centers.total(),
              min(centered, default=None))
        if size == 2:
            print("At 30030", hits[GAP])
            assert hits[GAP] == [(0, 8), (0, 10)]
        if size == 4:
            print("Four columns in range", dict(hits))
        if size >= 4:
            for step, shapes in (hits or {smallest: winners}).items():
                for columns in shapes:
                    print("Local witness", step, columns, witness(columns, step))
    return largest


def exceptions(max_step):
    """A hit equal to its blocking prime must be in the first row."""
    first_terms = [p for p in PRIMES if p > 13]
    checked = 0
    for a in first_terms:
        for d in range(GAP, max_step + 1, GAP):
            checked += 1
            # A single proper divisor certifies failure of the entire column.
            for i in range(1, 13):
                n = a + i * d
                if not fmpz(n).is_prime():
                    break
            else:
                raise AssertionError(("Exceptional complete column", a, d))
    print("Small prime starts, columns checked, complete", len(first_terms), checked, 0)


def forced_rows():
    for x in (-6, -2, 2, 4, 6):
        invariant = gcd(START + x, GAP)
        if invariant > 1:
            print("Column blocked in every row", x, invariant)
            continue
        row = (2 * (START + x)) % 17
        n = START + row * GAP + x
        assert row in ROWS and n % 17 == 0 and n > 17
        print("Offset, row from one, multiple of 17", x, row + 1, n)


def windows():
    runs = defaultdict(list)
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            a, d, length, end = (int(row[key]) for key in ("first", "step", "length", "last"))
            assert a + (length - 1) * d == end <= LIMIT and d % GAP == 0
            runs[d].append((a, length))
    return runs


def neighbor_scan():
    """A 25-place row covers all 13 possible placements of the completed line."""
    primes = primes_through(isqrt(LIMIT))
    def trial(n):
        for p in primes:
            if p * p > n:
                return True
            if n % p == 0:
                return False
        return n >= 2

    runs = windows()
    nearest = []
    centered, sideways = [], []
    totals = Counter()
    for d, group in runs.items():
        whole = sorted((a + i * d, a) for a, length in group for i in range(length - 12))
        for (a, seed), (b, other) in combinations(whole, 2):
            if seed != other:
                nearest.append((b - a, d, a, b))
        for a, _ in whole:
            assert a - 12 > 1 and a + 12 * d + 12 <= LIMIT
            columns = {}
            for x in range(-12, 13):
                values = [a + i * d + x for i in ROWS]
                bits = [bool(fmpz(n).is_prime()) for n in values]
                assert bits == [trial(n) for n in values]
                columns[x] = sum(bits)
                if x == 0:
                    assert all(bits)
                    continue
                longest = max(map(len, "".join(str(int(b)) for b in bits).split("0")))
                record = (sum(bits), longest, a, d, x)
                sideways.append(record)
                if abs(x) <= 6:
                    centered.append(record)
                    if a == START and d == GAP and sum(bits):
                        print("Saved flank", record, [i+1 for i, b in enumerate(bits) if b])
            for left in range(-12, 1):
                totals[sum(columns[x] for x in range(left, left + 13))] += 1
    assert totals.total() == 7748 and max(totals) == 35 and totals[35] == 1
    print("Windows, placements, best two scores", len(centered)//12, totals.total(),
          sorted(totals.items())[-2:])
    for name, records in (("Centered", centered), ("Anywhere", sideways)):
        for position in (0, 1):
            best = max(r[position] for r in records)
            winners = sorted(r for r in records if r[position] == best)
            print(name, ("population", "consecutive")[position], best, len(winners), winners[:4])
    print("Nearest pairs of different runs", sorted(nearest)[:3])
    assert min(nearest)[0] > 12


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    forced_rows()
    exceptions(column_bounds())
    neighbor_scan()
