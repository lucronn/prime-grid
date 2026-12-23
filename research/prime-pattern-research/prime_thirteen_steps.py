"""Exact step dependence of the five-neighbor rule by allowable center differences."""
from argparse import ArgumentParser
from collections import Counter
from csv import reader
from functools import cache, reduce
from itertools import combinations_with_replacement, product
from math import prod
from operator import and_
from pathlib import Path

from prime_thirteen_directions import FIRST, STEP, windows
from prime_thirteen_holdout_check import prime
from prime_thirteen_repeats_general import FIVE
from prime_thirteen_repeats_sides import AXES

LAST = 536_838_145
MAX_MULTIPLIER = (LAST - 12) // (12 * STEP)
VARIABLE = (17, 19, 23, 29, 31)
PERIOD = prod(VARIABLE)
PAIRS = tuple(combinations_with_replacement(range(4), 2))
GAPS = tuple(product(range(-12, 13), repeat=2))
# A signed displacement represents a unique pair in different orientations.
# For a common orientation, retain only positive displacements.
POSITIVE = sum(1 << i for i, gap in enumerate(GAPS) if gap > (0, 0))
FIXED = (1 << len(GAPS)) - 1
FULL = len(FIVE)


@cache
def gap_masks(p, step):
    masks = [0] * p
    for i, (u, v) in enumerate(GAPS):
        masks[(u * step + v) % p] |= 1 << i
    return masks


def mask(p, step, drop):
    line = {r * step % p for r in range(-6, 7)}
    allowed = []
    for a, b in AXES:
        sides = {(-a * r * step - b * x) % p for k, (r, x) in enumerate(FIVE) if k != drop}
        allowed.append(set(range(p)) - line - sides)
    enabled = sum(1 << i for i, choices in enumerate(allowed) if choices)
    assert enabled in (0, 6, 9, 15)
    result = 0
    for k, (i, j) in enumerate(PAIRS):
        differences = {(y - x) % p for x in allowed[i] for y in allowed[j]}
        gaps = sum(gap_masks(p, step)[d] for d in differences)
        if i == j:
            gaps &= POSITIVE
        result |= gaps << (k * len(GAPS))
    return enabled, result


def tables(drop):
    initial = (15, (1 << (len(PAIRS) * len(GAPS))) - 1)
    for p in (2, 3, 5, 7, 11, 13):
        initial = intersect(initial, mask(p, 0, drop))
    return initial, {p: [mask(p, m * STEP % p, drop) for m in range(p)] for p in VARIABLE}


def intersect(left, right):
    return left[0] & right[0], left[1] & right[1]


def lookup(table, m):
    current, residues = table
    for p in VARIABLE:
        current = intersect(current, residues[p][m % p])
    return current


def status(state):
    axes, gaps = state
    if not axes & 1:
        return "blocked"
    if gaps & FIXED:
        return "fixed overlap"
    return "axes overlap" if gaps else "disjoint"


def period(table):
    """Count all CRT classes, merging identical surviving placement sets."""
    initial, residues = table
    states = Counter({initial: 1})
    for p in VARIABLE:
        updated = Counter()
        for right, nr in Counter(residues[p]).items():
            for left, nl in states.items():
                updated[intersect(left, right)] += nl * nr
        states = updated
        print("Through", p, "states", len(states), "classes", states.total())
    summary = Counter()
    for state, n in states.items():
        summary[status(state), state[0]] += n
    assert summary.total() == PERIOD
    print("Period", PERIOD, summary)
    return summary


def placements(bits):
    while bits:
        low = bits & -bits
        k, i = divmod(low.bit_length() - 1, len(GAPS))
        yield PAIRS[k], GAPS[i]
        bits ^= low


def area(bits):
    return max(((13 - abs(u)) * (13 - abs(v)) for _, (u, v) in placements(bits)), default=0)


def separation(filters, summary):
    initial, residues = filters[FULL]
    assert [m for m, state in enumerate(residues[17]) if not state[0] & 1] == [16]
    assert [m for m, state in enumerate(residues[17]) if not state[0] & 2] == [1]
    # The same center with a reversed vertical axis needs only 22 primes.
    reflection = 1 << (PAIRS.index((0, 2)) * len(GAPS) + GAPS.index((0, 0)))
    assert initial[1] & reflection
    for p in VARIABLE:
        blocked = [m for m, (_, g) in enumerate(residues[p]) if not g & reflection]
        assert blocked == ([1, 16] if p == 17 else [])
    # For any first center up to 37 a required mark must be composite.
    # The first center exceeds 13 since it must be coprime to the step.
    for first in range(14, 38):
        for sign in (1, -1):
            assert any((first + sign * col) % p == 0 for col in (-2, 0, 4, 6)
                       for p in (2, 3, 5, 7, 11, 13))
    base = initial[1] & residues[17][1][1]
    assert list(placements(base)) == [((0, 3), (-10, 4)), ((0, 3), (7, 4))]
    # Product of independent permitted counts, with inclusion-exclusion.
    totals = Counter()
    for bits in (base & -base, base ^ (base & -base), base):
        passed = 1
        for p in VARIABLE[1:]:
            failed = [m for m, (_, g) in enumerate(residues[p]) if bits & g != bits]
            passed *= p - len(failed)
            if bits != base:
                print("Blocked", list(placements(bits)), p, failed)
        totals[bits] = passed
    count = PERIOD // 17 - totals.total() + 2 * totals[base]
    assert count == summary["disjoint", 9]
    print("Both, either individually, neither", totals[base],
          [n for b, n in totals.items() if b != base], count)

    # Toggling one independent residue while fixing all the others must
    # change the answer for each prime in the claimed minimal period.
    for p, other in ((17, {19: 1}), (19, {}), (23, {}), (29, {23: 11}), (31, {23: 11})):
        defaults = {17: 1, **other}
        outcomes = set()
        for m in range(p):
            current = initial
            for q in VARIABLE:
                current = intersect(current, residues[q][m if q == p else defaults.get(q, 0)])
            outcomes.add(status(current) == "disjoint")
        assert outcomes == {False, True}

    for k, (small, by_prime) in enumerate(filters):
        states = Counter({(small[1] & by_prime[17][1][1], base): 1})
        for p in VARIABLE[1:]:
            updated = Counter()
            for m in range(p):
                for (gaps, whole), n in states.items():
                    updated[gaps & by_prime[p][m][1], whole & residues[p][m][1]] += n
            states = updated
        histogram = Counter()
        forced = []
        for (gaps, whole), n in states.items():
            if not whole or k == FULL:
                histogram[area(gaps)] += n
                forced.append(gaps)
        print("Area", k, sorted(histogram.items()), "common", list(placements(reduce(and_, forced))))
        if k == FULL:
            assert histogram[0] == count and histogram.total() == PERIOD // 17
        else:
            assert histogram.total() == count and histogram[0] == 0


def grid(tables, check):
    rows = {}
    categories = Counter()
    for m in range(1, MAX_MULTIPLIER + 1):
        axes, gaps = full = lookup(tables[FULL], m)
        drop_counts = [lookup(tables[k], m)[1].bit_count() for k in range(FULL)]
        step = m * STEP
        rows[step] = (step, axes & 1, (axes >> 1) & 1, (gaps & FIXED).bit_count(),
                      gaps.bit_count(), *drop_counts)
        categories[status(full), axes, status(full) == "disjoint" and all(drop_counts)] += 1
    print("Grid", len(rows), categories)
    print("Map", Counter(area(lookup(tables[FULL], m)[1]) for m in range(1, MAX_MULTIPLIER+1, 17)))
    print("Counts at the original step", rows[STEP])
    examples = {}
    for m in range(1, MAX_MULTIPLIER + 1):
        if status(lookup(tables[FULL], m)) == "disjoint":
            remaining = lookup(tables[4], m)[1]
            examples.setdefault(area(remaining), (m, list(placements(remaining))))
    for value, (m, cases) in sorted(examples.items()):
        print("Drop E", value, "first m", m, "witness",
              next((pair, (u, v)) for pair, (u, v) in cases if (13-abs(u))*(13-abs(v)) == value))
    if check:
        with check.open() as stream:
            records = reader(stream)
            assert next(records) == "step,original,flip,fixed,any,dropA,dropB,dropC,dropD,dropE".split(",")
            for row, other in zip(rows.values(), records, strict=True):
                assert row == tuple(map(int, other)), (row, other)
        print("All grid rows independently matched", len(rows))
    return rows


def census(table, rows):
    counts, hits = Counter(), []
    for first, d in windows():
        assert d in rows and first > 37
        center = first + 6 * d
        axes, gaps = state = lookup(table, d // STEP)
        counts[status(state), axes] += 1
        for i, (a, b) in enumerate(AXES):
            if all(prime(center + a * r * d + b * x) for r, x in FIVE):
                assert axes & (1 << i)
                hits.append((first, d, a, b, gaps.bit_count()))
    assert counts.total() == 596 and (FIRST, STEP, 1, 1, 0) in hits
    print("Census", counts, "hits", hits)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", type=Path, help="CSV from prime_thirteen_steps_check.cpp")
    args = parser.parse_args()
    assert __debug__
    filters = [tables(k) for k in range(FULL + 1)]
    summary = period(filters[FULL])
    separation(filters, summary)
    rows = grid(filters, args.check)
    census(filters[FULL], rows)


if __name__ == "__main__":
    main()
