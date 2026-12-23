"""Find the minimum separation for two distinct uniform rank fits through row 7."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from flint import fmpz

from prime_thirteen_ranks import COUNT, forcing_subsets, limits
from prime_thirteen_ranks_disjoint import (GAP, OFFSETS, SIZE, START, fits, prime_grid, prime_list,
                                          rank_centers)
from prime_thirteen_ranks_two import paired_columns, selections

LIMIT = 38
ORIGINAL = set(map(int, START + OFFSETS))


def scan(primes, raw, gap):
    # The ordinary wheel skips a strip with one nonunit column. Include
    # both covers using the sole all-prime column even if there is no mix.
    starts = sorted(set(paired_columns(raw, gap)) | {START-gap, START})
    sources, rows = selections(primes, starts, gap)
    if len(rows):
        error, unique, retained = rank_centers(rows, len(primes))
    else:
        unique = retained = np.zeros(0, dtype=bool)

    hits = []
    for index in np.flatnonzero(retained):
        start = int(sources[index])
        positions = tuple(map(int, rows[index]))
        values = primes[rows[index]-1]
        rank, value = fits(primes, values, positions)
        assert rank[3] and rank[0] == error[index] and rank[1]+6*rank[2] == positions[6]
        if not value[3] or rank[2] == value[2] or value[1]+6*value[2] != positions[6]:
            continue
        shifts = values - start - OFFSETS
        assert set(shifts) == {0, gap}
        mask = sum(1 << int(i) for i in np.flatnonzero(shifts))
        hit = (gap, start, mask, rank[2], value[2], rank[1], value[1], rank[0], value[0])
        hits.append(hit)
    original = (sources == START) | (sources == START-gap)
    for name, take in (("total", np.ones(len(rows), dtype=bool)),
                       ("original", original), ("other", ~original)):
        def include(start):
            return name == "total" or ((start in (START, START-gap)) == (name == "original"))

        winners = [h[1] for h in hits if include(h[1])]
        yield ("S", gap, name, sum(map(include, starts)), len(np.unique(sources[take])),
               int(take.sum()), int(unique[take].sum()), int(retained[take].sum()),
               len(winners), len(set(winners)))
    for hit in hits:
        yield ("H", *hit)


def selected(hit):
    _, gap, start, mask, *_ = hit
    return start+OFFSETS+gap*((mask >> np.arange(13)) & 1)


def certificates(values, positions, fitted, radius, reference):
    """All inclusion-minimal sets of rows forcing the same unique fit and budget."""
    left, right = limits(values, positions, radius, reference)
    assert all(1 < lo < hi < COUNT for lo, hi in zip(left, right, strict=True))
    # Bounds on omitted rows cannot rule out either neighboring step.
    assert 13 < fitted[0] and fitted[-1] <= COUNT-12
    below = fitted-left
    above = right-fitted
    assert min(below) == min(above) == 0
    delta = fitted-positions if reference is None else reference[fitted-1]-values
    tight = set(np.flatnonzero(abs(delta) == radius))
    assert tight
    # A pair i < j rules out a step one smaller when the two
    # corresponding slacks sum to less than the change j-i.
    lower, upper = [], []
    for i, j in combinations(range(13), 2):
        if above[i]+below[j] < j-i:
            lower.append({i, j})
        if below[i]+above[j] < j-i:
            upper.append({i, j})
    candidates = set()
    for lo in lower:
        for hi in upper:
            rows = lo | hi
            if rows & tight and min(below[list(rows)]) == min(above[list(rows)]) == 0:
                candidates.add(frozenset(i+1 for i in rows))
    assert candidates
    return {s for s in candidates if not any(t < s for t in candidates)}


def verify_rows(primes, hits):
    sizes, omitted = Counter(), 0
    fourth = defaultdict(set)
    for h in hits:
        values = selected(h).astype(primes.dtype)
        positions = primes.searchsorted(values)+1
        assert np.array_equal(values, primes[positions-1])
        if h[6]+3*h[4] == positions[3]+1 and primes[positions[3]] == values[3]+4:
            fourth[h[1], h[2]].add((h[4:8], int(values[6])))
        fits_by_row = []
        for k, reference in enumerate((None, primes)):
            line = h[6+k]+np.arange(13)*h[4+k]
            certs = certificates(values, positions, line, h[8+k], reference)
            if h[1] == 4 and h[2] == 280_540_567:
                exhaustive = forcing_subsets(values, positions.tolist(), h[8+k], reference)
                assert set(map(frozenset, exhaustive)) == {s for s in certs if len(s) <= 3}
            fits_by_row.append(certs)
        rank, value = fits_by_row
        joint = {a | b for a in rank for b in value}
        size = min(map(len, joint))
        sizes[min(map(len, rank)), min(map(len, value)), size] += 1
        omitted += any(7 not in s for s in joint)
        if h[1] == 4 and h[2] == 280_540_567:
            print("Closest", h, "values", values.tolist(), "ranks", positions.tolist())
            print("Smallest joint certificates", sorted(sorted(s) for s in joint if len(s) == size))
    print("Minimum rows (places, values, joint)", sizes, "can omit middle", omitted)
    print("Fourth row one rank and four integers short", len(fourth), set().union(*fourth.values()))


def compare_four(hits):
    columns = defaultdict(set)
    for _, gap, start, mask, *_ in hits:
        if gap == 4:
            columns[start].add(mask)
    switches = [2, 3, 4, 8, 12]
    originals = {sum(1 << (i-1) for i in group)
                 for k in range(1, 6) for group in combinations(switches, k)}
    assert columns == {START: originals, 280_540_567: {1285, 1293}}
    for start in columns:
        fourth = start+3*GAP
        assert [int(fmpz(fourth+i).is_prime()) for i in range(5)] == [1, 0, 0, 0, 1]


def summarize(primes, records):
    for group in ("total", "original", "other"):
        counts = [entry[3:] for entry in records if entry[0] == "S" and entry[2] == group]
        print("Totals", group, np.sum(counts, axis=0).tolist())

    hits = [h for h in records if h[0] == "H"]
    compare_four(hits)
    fresh = [h for h in hits if ORIGINAL.isdisjoint(selected(h))]
    assert fresh == [h for h in hits if START not in (h[2], h[2]+h[1])]
    groups = defaultdict(list)
    for h in fresh:
        groups[h[1], h[2], *h[4:]].append(h[3])
    print("Disjoint selections, strips, starts, fitted pairs, centers", len(fresh),
          len({h[1:3] for h in fresh}), len({h[2] for h in fresh}), len(groups),
          len({selected(h)[6] for h in fresh}))
    print("Step differences", Counter(h[4]-h[5] for h in fresh))
    print("Closest fresh pairs")
    for count in range(1, 7):
        eligible = [h for h in fresh if min(h[3].bit_count(), 13-h[3].bit_count()) <= count]
        if eligible:
            least = min(h[1] for h in eligible)
            ties = [h for h in eligible if h[1] == least]
            print("At most", count, "gap", least, "ties", len(ties), Counter(h[2] for h in ties))
        else:
            print("At most", count, "no hits")

    assert min(h[1] for h in fresh) == 4
    # Any row-1 choice of 2 or 3 implies -2 <= start <= 3.
    # On row 3 none of the five possible positions is prime.
    assert all(not fmpz(2*GAP+t).is_prime() for t in range(-2, 8))
    assert all(not fmpz(SIZE-12*GAP+t).is_prime() for t in range(-3, 5))
    verify_rows(primes, fresh)
    verify_rows(primes, [h for h in hits if h not in fresh])


def main():
    _, raw = prime_grid(1, SIZE)
    primes = prime_list(raw)
    records = [entry for gap in range(1, LIMIT+1) for entry in scan(primes, raw, gap)]
    for entry in sorted(records):
        print(*entry)
    summarize(primes, records)
    if len(sys.argv) == 2:
        replay = Path(sys.argv[1]).read_text().splitlines()
        expected = [" ".join(map(str, entry)) for entry in records]
        assert sorted(replay) == sorted(expected)
        print("Exact independent match", len(records))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
