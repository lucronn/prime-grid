"""Find the largest common selection across any set of side-column distances."""
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

from prime_thirteen_core_shapes import N, FULL, bits, matching
from prime_thirteen_swaps import (
    SAVED, algebra, chains, check_sites, read_hits, selected, templates, windows,
)

DIGEST = "71abaf5713eb07fd5e133d984777746bf1bee924c99cc883cff5c212546cac9b"


def subsets(items, minimum):
    for n in range(minimum, len(items)+1):
        yield from combinations(items, n)


def aligned(table, step):
    """Group signed distances by residue, then match compatible site indices."""
    families = defaultdict(list)
    for d in table:
        r = d % step
        signed = d if r <= step-r else -d
        families[signed % step].append(signed)

    results = {}
    for family in families.values():
        family.sort()
        for i, start in enumerate(family):
            close = [d for d in family[i+1:] if d-start <= (N-1)*step]
            for more in subsets(close, 1):
                shifts = (start, *more)
                offsets = tuple((d-start)//step for d in shifts)
                left = right = FULL
                for j, d in zip(offsets, shifts, strict=True):
                    x, y = table[abs(d)]
                    if d < 0:
                        x, y = y, x
                    left &= x >> j
                    right &= y >> (offsets[-1]-j)
                if left | right:
                    key = tuple(sorted(map(abs, shifts)))
                    assert key not in results
                    k = matching(left, right, offsets)
                    assert 1 <= k <= N+1-len(key)
                    results[key] = k, offsets
    return results


def independent(values, locations):
    """Branch on a row conflict between two actual primes. No sign information."""
    conflicts = defaultdict(set)
    for rows in locations:
        occupants = {}
        for p in values:
            row = rows[p]
            if row in occupants:
                q = occupants[row]
                conflicts[p].add(q)
                conflicts[q].add(p)
            occupants[row] = p

    @lru_cache(maxsize=None)
    def solve(remaining):
        for p in sorted(remaining):
            clashes = remaining & conflicts[p]
            if clashes:
                keep = solve(remaining - clashes - {p}) | {p}
                skip = solve(remaining - {p})
                return keep if len(keep) >= len(skip) else skip
        return remaining

    result = solve(frozenset(values))
    solve.cache_clear()
    return tuple(sorted(result))


def direct(table, start, step):
    """Invert each prime value to its distances. Test every subset by row."""
    locations = {}
    distance_lists = defaultdict(list)
    for d, (left, right) in sorted(table.items()):
        where = {}
        for shift, mask in ((-d, left), (d, right)):
            for i in bits(mask):
                p = start+i*step+shift
                assert p not in where
                where[p] = i
                distance_lists[p].append(d)
        locations[d] = where

    shared = defaultdict(list)
    for p, distances in distance_lists.items():
        if len(distances) > 1:
            for key in subsets(distances, 2):
                shared[key].append(p)
    cores = {}
    for key, values in shared.items():
        rows = [locations[d] for d in key]
        core = independent(values, rows)
        assert all(len({view[p] for p in core}) == len(core) for view in rows)
        cores[key] = core
    return cores


def twelve_chains(line, moves):
    records = Counter()
    for path in chains(moves):
        key = tuple(sorted(d for d, _ in path))
        core = set.intersection(*(selected(*line, *point) for point in path))
        assert len(core)+len(key) == N+1
        records[key] += 1
    return records


def triangles(table, edges):
    larger = defaultdict(set)
    for d, e in edges:
        larger[d].add(e)
    for d, e in edges:
        for f in sorted(larger[d] & larger[e]):
            key = (d, e, f)
            yield key, tuple((table[x][0] & table[x][1]).bit_count() for x in key)


def report(records, lines, tables, verified):
    for m, data in sorted(records.items()):
        best = max(len(core) for _, _, _, core, _ in data)
        winners = [item for item in data if len(item[3]) == best]
        winner_lines = {line for line, *_ in winners}
        print("m sets best winners windows runs chain-sets chain-count", m, len(data), best,
              len(winners), len(winner_lines), len({lines[line] for line in winner_lines}),
              sum(bool(row[-1]) for row in winners), sum(row[-1] for row in winners))
        print("Winning shapes", Counter(row[2] for row in winners).most_common(10))
        for line, key, _, _, _ in winners:
            for d in key:
                if (line, d) not in verified:
                    check_sites(*line, d, tables[line][d])
                    verified.add((line, d))
        for row in winners[:3]:
            print("Record", *row)
        other = next((row for row in winners if not row[-1]), None)
        if other:
            print("Outside chain", *other)


def census(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    lines = windows()
    tables = read_hits(path, lines)
    assert sum(map(len, tables.values())) == 119436
    patterns = templates()
    records = defaultdict(list)
    original = defaultdict(list)
    counts = Counter()
    triples = []
    verified = set()
    for line, table in tables.items():
        ranked = aligned(table, line[1])
        cores = direct(table, *line)
        assert ranked.keys() == cores.keys()
        moves = algebra(table, line[1], patterns)
        paths = twelve_chains(line, moves)
        pairs = {key for key in paths if len(key) == 2}
        assert pairs == {key for key, core in cores.items() if len(core) == 12}
        for key, doubles in triangles(table, pairs):
            triples.append((line, key, doubles))
            for d in key:
                check_sites(*line, d, table[d])
                verified.add((line, d))
        for key, core in cores.items():
            k, offsets = ranked[key]
            m = len(key)
            assert len(core) == k and (not paths[key] or k+m == N+1)
            record = line, key, offsets, core, paths[key]
            records[m].append(record)
            counts[m, k] += 1
            if line == SAVED:
                original[m].append(record)
                if m >= 3:
                    print("Original group", *record)
        assert paths.keys() <= cores.keys()
    assert counts[2, 12] == 1374 and counts[6, 8] > 0
    assert len(original[2]) == 16
    print("All groups by (m,k)", sorted(counts.items()), counts.total())
    print("Original line")
    report(original, lines, tables, verified)
    print("Entire grid")
    report(records, lines, tables, verified)
    print("Reselection triangles", len(triples), triples[:5])
    print("Verified views", len(verified))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    census(Path(sys.argv[1]))
