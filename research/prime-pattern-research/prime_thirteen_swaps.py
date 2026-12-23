"""Classify changes in distance retaining 12 of 13 selected prime neighbors."""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path
import sys

from flint import fmpz

from prime_thirteen_neighbors import FULL, GAP, HALF, SAVED, SIZE, windows

N = 13


def choices(required_left, required_right):
    free = FULL ^ (required_left | required_right)
    bits = free
    while True:
        yield required_left | bits
        if not bits:
            break
        bits = (bits-1) & free


def word(mask):
    return "".join("L" if mask & 1 << i else "R" for i in range(N))


def forced_at_both(first, second, t):
    # Either endpoint seeing a prime forces its partner to choose it too
    # if every row has only one choice. Test both possible directions.
    return (first & (FULL >> t)) == second >> t and (second & (FULL >> t)) == first >> t


def check_holes(valid, t):
    classes = [range(i, N, t) for i in range(t)]
    chain, = (seq for seq in classes if len(seq) % 2)
    rows = {i+1 for i in chain[::2]}
    counts = Counter()
    for x, y in valid:
        # D = 100, distances 17 and 17+100t give unambiguous signed alignment.
        pair = (17, x), (17+100*t, y)
        holes = tuple(row for row, _ in changed((2000, 100), pair))
        counts[holes] += 1
        if forced_at_both(x, y, t):
            assert set(holes) <= {min(rows), max(rows)}
        if t == 3:
            for i, j in ((2, 5), (3, 6), (8, 11), (9, 12)):
                assert word(x)[i-1] == word(y)[j-1] == "L"
                assert word(x)[j-1] == word(y)[i-1] == "R"
    assert counts == {(i, j): 4 for i in rows for j in rows}


def templates():
    # Use signed distances x, x+tD, so a left choice moves down by t.
    # A bit in both incoming masks gives a choice of two shared primes.
    pairs = {}
    for t in range(1, N):
        sizes = [len(range(i, N, t)) for i in range(t)]
        bound = sum(2*(m//2) for m in sizes)
        best = 0
        valid = set()
        for first in range(FULL+1):
            left = (first << t) & FULL
            right = (FULL ^ first) >> t
            available = (left | right).bit_count()
            best = max(best, available)
            if available == 12:
                for second in choices(left & ~right, right & ~left):
                    valid.add((first, second))
        assert best == bound
        forced = sum(forced_at_both(x, y, t) for x, y in valid)
        if valid:
            odd, = (m for m in sizes if m & 1)
            assert len(valid) == (odd+1)**2 and forced == 4
            check_holes(valid, t)
            pairs[t] = valid
        print("Jump, maximum, pairs at 12, forced-compatible", t, best, len(valid), forced)
    assert set(pairs) == {1, 2, 3, 6, 7}
    outgoing = {t: {x for x, _ in hits} for t, hits in pairs.items()}
    incoming = {t: {y for _, y in hits} for t, hits in pairs.items()}
    for t in pairs:
        assert incoming[t] == {FULL ^ x for x in outgoing[t]}
        for s in pairs:
            if t < s:
                assert bool(outgoing[t] & outgoing[s]) == ((t, s) == (6, 7))
            assert bool(incoming[t] & outgoing[s]) == (t == s == 1)
    print("Interior masks at step one", sorted(map(word, incoming[1] & outgoing[1])))
    print("Common starts at 6,7", sorted(map(word, outgoing[6] & outgoing[7])))
    return pairs


def read_hits(path, lines):
    tables = {line: {} for line in lines}
    with path.open() as stream:
        for record in stream:
            a, step, d, left, right = map(int, record.split())
            table = tables[a, step]
            assert d not in table and 0 < d <= min(a-1, SIZE-a-12*step)
            assert d % 2 == 0 and (left | right) == FULL
            assert d > 12*step or d % step
            assert 2*d > 12*step or 2*d % step
            table[d] = left, right
    assert len(tables[SAVED]) == 159
    assert sum(d <= HALF for table in tables.values() for d in table) == 40
    return tables


def fits(mask, sites):
    left, right = sites
    return not (mask & ~left or (FULL ^ mask) & ~right)


def algebra(table, step, pairs):
    found = {}
    for d, sites in table.items():
        for t, moves in pairs.items():
            for sign in (1, -1):
                e = sign*d + t*step
                if e <= d or e not in table:
                    continue
                for x, y in moves:
                    left = x if sign > 0 else FULL ^ x
                    if fits(left, sites) and fits(y, table[e]):
                        key = (d, left), (e, y)
                        assert key not in found
                        found[key] = sign*t
    return found


def selected(a, step, d, mask):
    return {a+i*step+(-d if mask >> i & 1 else d) for i in range(N)}


def direct(table, a, step):
    # Independent search. Group by actual prime values, then enumerate
    # every permitted path for pairs with at least 12 common side values.
    locations = defaultdict(list)
    for d, (left, right) in table.items():
        for sign, mask in ((-1, left), (1, right)):
            while mask:
                i = (mask & -mask).bit_length()-1
                locations[a+i*step+sign*d].append(d)
                mask &= mask-1
    count = Counter(pair for ds in locations.values() for pair in combinations(ds, 2))
    paths = {}
    edges = set()
    for (d, e), shared in count.items():
        if shared < 12:
            continue
        for distance in (d, e):
            if distance in paths:
                continue
            left, right = table[distance]
            options = [0]
            for i in range(N):
                row = 1 << i
                options = ([m | row for m in options] if left & row else []) + (
                    options if right & row else [])
            paths[distance] = [(m, selected(a, step, distance, m)) for m in options]
        for first, values in paths[d]:
            for second, others in paths[e]:
                common = len(values & others)
                assert common < 13
                if common == 12:
                    edges.add(((d, first), (e, second)))
    return edges


def chains(edges):
    # Keep one word at each distance, even when both sides could be prime.
    graph = defaultdict(list)
    for x, y in edges:
        graph[x].append(y)
        graph[y].append(x)

    def visit(path):
        ends = {d for d, _ in path}
        for point in graph[path[-1]]:
            if point[0] in ends:
                assert point != path[0] or len(path) == 2
                continue
            extended = path + (point,)
            if extended[0] < extended[-1]:
                yield extended
            yield from visit(extended)

    for start in graph:
        yield from visit((start,))


def check_sites(a, step, d, sites):
    numbers = set()
    for i in range(N):
        p = a+i*step
        for value, mask in zip((p-d, p, p+d), (sites[0], FULL, sites[1]), strict=True):
            numbers.add(value)
            assert bool(fmpz(value).is_prime()) == bool(mask & 1 << i)
    assert len(numbers) == 39


def original_checks(results):
    line = results[SAVED]
    assert any(d == 1_223_634 and e == 1_313_724 for (d, _), (e, _) in line)
    other = results[276_728_119, 510_510]
    assert any(d == 12_456_708 and e == 13_988_238 for (d, _), (e, _) in other)


def odd_lengths():
    # Maximum matching on two copies of rows 0..n-1 joined at distance t.
    # Augment one row at a time, independent of the residue-chain proof.
    for n in range(3, 102, 2):
        for t in range(1, n):
            matched = {}

            def insert(i, seen):
                for j in (i-t, i+t):
                    if j < 0 or j >= n or j in seen:
                        continue
                    seen.add(j)
                    if j not in matched or insert(matched[j], seen):
                        matched[j] = i
                        return True
                return False

            for i in range(n):
                insert(i, set())
            assert len(matched) < n
            assert (len(matched) == n-1) == (n % (2*t) in {1, 2*t-1})


def changed(line, edge):
    first, second = edge
    values = [selected(*line, *path) for path in edge]
    losses = []
    for (d, mask), old, new in zip((first, second), values, reversed(values), strict=True):
        p, = old - new
        row, = (i+1 for i, side in enumerate(word(mask))
                if line[0]+i*line[1]+(d if side == "R" else -d) == p)
        losses.append((row, p))
    return losses


def compare(hits, lines, tables):
    only_three = []
    types = Counter()
    holes = defaultdict(Counter)
    signatures = defaultdict(Counter)
    variable = Counter()
    longest = []
    best = 0
    common_three = Counter()
    lengths = Counter()
    forced_record = ()
    for line, moves in hits.items():
        steps = {abs(t) for t in moves.values()}
        if len(steps) == 5:
            print("All five jumps", line)
        if steps == {3}:
            only_three.append((line, len({(x[0], y[0]) for x, y in moves})))
        by_pair = defaultdict(set)
        for edge, jump in moves.items():
            changes = changed(line, edge)
            (_, first), (_, second) = edge
            signatures[abs(jump)][first if jump > 0 else first ^ FULL, second] += 1
            missing = tuple(row for row, _ in changes)
            holes[abs(jump)][missing] += 1
            by_pair[edge[0][0], edge[1][0]].add(missing)
            if line == SAVED:
                print("Changed", edge, changes)
        variable.update(len(holes_at_pair) for holes_at_pair in by_pair.values())
        for chain in chains(moves):
            lengths["all", len(chain)] += 1
            if all(m not in (0, FULL) for _, m in chain):
                lengths["mixed", len(chain)] += 1
            if all(not (tables[line][d][0] & tables[line][d][1]) for d, _ in chain):
                lengths["forced", len(chain)] += 1
                if len(chain) > len(forced_record):
                    forced_record = tuple((line, d, word(x)) for d, x in chain)
            if len(chain) < 3:
                continue
            jumps = tuple(abs(moves[tuple(sorted(edge))]) for edge in zip(chain, chain[1:]))
            types[jumps] += 1
            values = [selected(*line, *point) for point in chain]
            common = set.intersection(*values)
            if len(chain) == 3:
                common_three[len(common)] += 1
            if len(chain) > best:
                longest.clear()
                best = len(chain)
            if len(chain) == best:
                longest.append((line, lines[line], [(d, word(m)) for d, m in chain],
                                sorted(common), len(set.union(*values))))
    for floor in (1, 3):
        group = [(line, n) for line, n in only_three if n >= floor]
        print("Only three, minimum pairs, windows, runs, distribution", floor, len(group),
              len({lines[line] for line, _ in group}), Counter(n for _, n in group))
        if floor == 3:
            print("Three or more", group)
    for jump in sorted(holes):
        print("Loss and gain by row", jump, sorted(holes[jump].items()))
        print("Word pairs observed, minimum frequency", jump,
              len(signatures[jump]), min(signatures[jump].values()))
    print("Different hole pairs at fixed distances", variable)
    print("Lengths", lengths, "Longest forced", forced_record)
    print("Ordered jump sequences", types, "Three-way intersection", common_three)
    for record in longest:
        print("Full chain", record)


def census(path):
    odd_lengths()
    pairs = templates()
    lines = windows()
    tables = read_hits(path, lines)
    totals = Counter()
    examples = {}
    counts = Counter()
    hits = {}
    distance_pairs = Counter()
    for line, table in tables.items():
        a, step = line
        bound = min(a-1, SIZE-a-12*step)
        invalid = {d for i in range(1, N) for d in (i*step, i*step//2) if d <= bound}
        totals["eligible"] += bound-len(invalid)
        totals["distances"] += len(table)
        totals["outside wheel"] += sum(gcd(a*a-d*d, GAP) > 1 for d in table)
        totals["forced distances"] += sum(not (x & y) for x, y in table.values())
        totals["path choices"] += sum(1 << (x & y).bit_count() for x, y in table.values())
        moves = algebra(table, step, pairs)
        assert moves.keys() == direct(table, a, step)
        if not moves:
            continue
        hits[line] = moves
        verified = {d for edge in moves for d, _ in edge}
        for d in verified:
            check_sites(a, step, d, table[d])
        totals["distances in pairs"] += len(verified)
        distinct = set()
        for edge, signed in moves.items():
            (d, first), (e, second) = edge
            t = abs(signed)
            forced = all(not (table[x][0] & table[x][1]) for x in (d, e))
            straight = sum(x in (0, FULL) for x in (first, second))
            counts[t, "words"] += 1
            counts[t, "both straight"] += straight == 2
            counts[t, "one straight"] += straight == 1
            counts[t, "forced"] += forced
            if forced:
                counts[t, "forced mixed"] += straight == 0
                assert forced_at_both(first if signed > 0 else first ^ FULL, second, t)
            if (d, e) not in distinct:
                distance_pairs[signed] += 1
                distinct.add((d, e))
            example = a, step, d, word(first), e, word(second)
            examples.setdefault((t, forced, straight), example)
            if line == SAVED:
                print("Original", signed, forced, example)
    original_checks(hits)
    print("Census", totals)
    print("Windows with distances, with pairs, runs with pairs",
          sum(bool(t) for t in tables.values()), len(hits), len({lines[line] for line in hits}))
    print("Distinct pairs by jump (negative for sums)", distance_pairs, sum(distance_pairs.values()))
    for key, value in sorted(examples.items()):
        print("Example (jump, forced, straight count)", key, value)
    print("Counts", counts)
    compare(hits, lines, tables)
    return hits


if __name__ == "__main__":
    census(Path(sys.argv[1]))
