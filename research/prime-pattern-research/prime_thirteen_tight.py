"""Find the sharp symmetric-pair radius, dropping the four-point balance condition."""

from collections import Counter, defaultdict
from csv import writer
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
from random import Random

from flint import fmpz

from prime_thirteen_directions import FIRST, ROWS, STEP, windows
from prime_thirteen_plane import midpoint


def order(available):
    """Use the most flexible seven vertices for the exhaustive part of the search."""
    def score(group):
        memberships = Counter(midpoint(i, j) for i, j in combinations(group, 2))
        return prod(len(available[k])//2-6+r+1 for k, n in memberships.items() for r in range(n))

    end = max(combinations(ROWS, 7), key=score)
    order = [i for i in ROWS if i not in end]
    while len(end) > 3:
        tail = max(combinations(end, len(end)-1), key=score)
        order.extend(i for i in end if i not in tail)
        end = tail
    return order+list(end)


def assignments(i, neighbors, need, options, rng):
    """Solve a single row. Its incident edges all use different centers."""
    choices = [options[midpoint(i, j)] for j in neighbors]
    if len(neighbors) <= 6:
        split = len(neighbors)//2
        sums = defaultdict(list)
        for prefix in product(*map(sorted, choices[:split])):
            sums[sum(prefix)].append(prefix)
        for suffix in product(*map(sorted, choices[split:])):
            for prefix in sums.get(need[i]-sum(suffix), ()):
                yield prefix+suffix
        return
    # Spread each row's remaining error over the unsolved rows. Try a
    # few randomized prefixes, solve for the last three edges exactly.
    candidates = []
    for _ in range(8):
        prefix = []
        for j, possible in zip(neighbors[:-3], choices[:-3], strict=True):
            best = sorted(possible, key=lambda x: (abs(need[j]+x), x))
            prefix.append(rng.choice(best[:len(best)//2]))
        target = need[i]-sum(prefix)
        for x, y in product(*map(sorted, choices[-3:-1])):
            z = target-x-y
            if z in choices[-1]:
                values = (*prefix, x, y, z)
                cost = sum((need[j]+v)**2 for j, v in zip(neighbors, values, strict=True))
                candidates.append((cost, values))
    if candidates:
        yield min(candidates)[1]


def solve(vertices, need, options, rng):
    if len(vertices) == 1:
        assert need[vertices[0]] == 0
        return []
    i, *others = vertices
    if len(others) > 6:
        rng.shuffle(others)
    for values in assignments(i, others, need, options, rng):
        remaining = options.copy()
        targets = need.copy()
        edges = []
        for j, h in zip(others, values, strict=True):
            k = midpoint(i, j)
            remaining[k] = options[k] - {h, -h}
            targets[j] += h
            edges.append((i, j, h))
        rest = solve(vertices[1:], targets, remaining, rng)
        if rest is not None:
            return edges+rest
    return None


def tight(line, distances):
    radius = max(ds[5] for ds in distances)
    options = [{s*h for h in ds if h <= radius for s in (-1, 1)} for ds in distances]
    print("Radius, counts", radius, [len(ds)//2 for ds in options])
    vertices = order(options)
    rng = Random(13)
    for attempt in range(1, 151):
        edges = solve(vertices, [0]*13, options, rng)
        if edges:
            print("Attempt, order", attempt, vertices)
            break
    else:
        raise RuntimeError("No solution within trial budget")
    square = [[line[midpoint(i, j)] for j in ROWS] for i in ROWS]
    for i, j, h in edges:
        square[i][j] += h
        square[j][i] -= h
    primes = {x for row in square for x in row}
    assert len(primes) == 169 and all(fmpz(x).is_prime() for x in primes)
    assert all(x % d for x in primes for d in range(2, isqrt(x)+1))
    for k in ROWS:
        assert sum(square[k]) == sum(line) == sum(row[k] for row in square)
        assert sum(square[i][(2*k-i) % 13] for i in ROWS) == 13*line[k]
    print("Line, bottleneck rows, sum, original crop",
          line[0], [i+1 for i in ROWS if distances[i][5] == radius], sum(line),
          sum(p+h in primes for p in line for h in range(-6, 7)))
    return square


def census(radius):
    memo = {}
    counts = Counter()
    hits = []
    for start, step in windows():
        eligible = 0
        for i in ROWS:
            p = start+i*step
            assert p-radius > 3 and step >= STEP
            if p not in memo:
                memo[p] = [h for h in range(6, radius+1, 6)
                           if fmpz(p-h).is_prime() and fmpz(p+h).is_prime()]
            eligible += len(memo[p]) >= 6
        counts[eligible] += 1
        if eligible == 13:
            hits.append((start, step))
    assert sum(counts.values()) == 596 and len(memo) == 6524
    print("Rows with six pairs per window", sorted(counts.items()))
    print("All 13 eligible", hits, "distinct centers", len({p+k*d for p, d in hits for k in ROWS}))
    for start, step in hits:
        line = [start+i*step for i in ROWS]
        square = tight(line, [memo[p] for p in line])
        if start == FIRST and step == STEP:
            with Path(__file__).with_suffix(".csv").open("w", newline="") as out:
                writer(out, lineterminator="\n").writerows(square)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    census(1590)
