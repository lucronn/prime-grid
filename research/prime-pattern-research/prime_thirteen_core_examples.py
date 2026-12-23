"""Witnesses for the original triple and the two reselectable triangles."""
from collections import Counter
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import sys

from prime_thirteen_core_shapes import all_optima
from prime_thirteen_swaps import FULL, SAVED, choices, read_hits, selected, windows, word

CASES = [
    (SAVED, (1247046, 1337136, 1367166)),
    ((33478433, 4294290), (5368044, 9662334, 13956624)),
    ((204227593, 3063060), (62549646, 65612706, 68675766)),
]


def prime(x):
    return x >= 2 and all(x % n for n in range(2, isqrt(x)+1))


def changes(selection):
    (a1, b1), (a2, c1), (b2, c2) = selection
    return (a1 ^ a2, b1 ^ b2, c1 ^ c2)


def original_conflicts(distances, raw, optima):
    a, step = SAVED
    forced = frozenset.intersection(*optima)
    print("Compulsory", sorted(forced))
    permutation = (2, 5, 6, 7, 0, 1, 8, 3, 4)
    assert sorted(permutation) == list(range(9))
    counts = Counter(p for core in optima for p in core)
    for x, z in enumerate(permutation):
        j = (4-x+z)//2
        assert j in (0, 3, 4) and x+j == z+4-j
        left = a+x*step-distances[0]
        right = a+z*step+distances[2]
        assert all(len(core & {left, right}) == 1 for core in optima)
        print("Collision", j, x+j+1, left, right, counts[left], counts[right])
    excluded, = raw - counts.keys()
    print("Excluded prime", excluded)
    optional = sorted(counts.keys() - forced)
    for d in distances:
        for p, q in combinations(sorted(raw), 2):
            if q-p != 2*d:
                continue
            print("Competing for row", d, (p+d-a)//step+1, p, q)
    allowed = {forced | set(extra) for extra in combinations(optional, 9-len(forced))
               if all(q-p not in {2*d for d in distances}
                      for p, q in combinations(sorted(forced | set(extra)), 2))}
    assert allowed == optima.keys()


def tour(states):
    def distance(x, y):
        return sum((a ^ b).bit_count() for a, b in zip(x, y, strict=True))

    start = (455, 3640, 7764)
    keys = set(states.values())
    def components(graph):
        unseen = set(graph)
        sizes = []
        while unseen:
            stack = [unseen.pop()]
            size = 0
            while stack:
                here = stack.pop()
                size += 1
                for neighbor in graph[here]:
                    if neighbor in unseen:
                        unseen.remove(neighbor)
                        stack.append(neighbor)
            sizes.append(size)
        return sorted(sizes)

    graph = {v: {u for u in states if distance(v, u) == 1} for v in states}
    reduced = {key: set() for key in keys}
    for v, neighbors in graph.items():
        for u in neighbors:
            if states[u] != states[v]:
                reduced[states[v]].add(states[u])
            if (v[1] ^ u[1]) == 16:
                assert states[u] == states[v]
    for g in (graph, reduced):
        print("Components and degrees", components(g), Counter(map(len, g.values())))

    axis = [(455, 3640, 7796), (455, 3640, 7764), (455, 3624, 7764),
            (327, 3624, 7764), (327, 3624, 5716)]
    full_positions, core_positions = {}, {}
    for i, (a, b, c) in enumerate(axis):
        for u, v in product(range(2), repeat=2):
            mask = (a, b ^ (u << 9), c ^ (v << 6))
            full_positions[mask] = (i, u, v)
            core_positions[states[mask]] = ((0, 1, 1, 2, 2)[i], u, v)
    for positions, edges in ((full_positions, graph), (core_positions, reduced)):
        assert positions.keys() == edges.keys()
        assert len(set(positions.values())) == len(edges)
        for v, u in combinations(edges, 2):
            adjacent = sum(abs(i-j) for i, j in zip(positions[v], positions[u], strict=True)) == 1
            assert adjacent == (u in edges[v])

    def cycle(path, used, limit):
        current = path[-1]
        if len(used) == len(keys):
            return path if distance(current, path[0]) <= limit else None
        for v in sorted(states, key=lambda x: (distance(x, current), x)):
            if states[v] in used or distance(current, v) > limit:
                continue
            answer = cycle(path+[v], used | {states[v]}, limit)
            if answer:
                return answer
        return None

    for limit in (1, 2):
        route = cycle([start], {states[start]}, limit)
        print("Cycle from start", limit, route)
        if not route:
            route = next((path for v in states if (path := cycle([v], {states[v]}, limit))), None)
            print("Any cycle", limit, route)
        if route:
            expanded = []
            for x, y in zip(route, route[1:]+route[:1], strict=True):
                expanded.append(x)
                if distance(x, y) == 2:
                    middle, = graph[x] & graph[y]
                    expanded.append(middle)
            assert len(expanded) == 14 and {states[x] for x in expanded} == keys
            moves = []
            for x, y in zip(expanded, expanded[1:]+expanded[:1], strict=True):
                assert y in graph[x]
                change, = [(col, (a ^ b).bit_length()) for col, a, b in
                           zip("ABC", x, y, strict=True) if a != b]
                assert len(states[x] & states[y]) == (9 if change == ("B", 5) else 8)
                moves.append(change)
            print("Tour", moves)
            break
    else:
        raise AssertionError("Missing tour")


def witness(line, distances, table):
    a, step = line
    offsets = tuple((d-distances[0])//step for d in distances)
    assert all(d == distances[0]+j*step for j, d in zip(offsets, distances, strict=True))
    sites = [table[d] for d in distances]
    options = []
    for d, (left, right) in zip(distances, sites, strict=True):
        for i in range(13):
            p = a+i*step
            assert prime(p)
            assert prime(p-d) == bool(left & 1 << i)
            assert prime(p+d) == bool(right & 1 << i)
        options.append({m: selected(a, step, d, m)
                        for m in choices(FULL ^ right, FULL ^ left)})

    raw = set.intersection(*(set.union(*paths.values()) for paths in options))
    print("Start, step, distances", line, distances)
    limit, solutions = all_optima(offsets)
    print("Geometric maximum and number of cores", limit, len(solutions))
    print("Raw intersection", len(raw), sorted(raw))
    best = -1
    optima = Counter()
    states = {}
    tie = None
    for x, y, z in product(*[view.items() for view in options]):
        core = x[1] & y[1] & z[1]
        if len(core) < best:
            continue
        if len(core) > best:
            optima.clear()
            states.clear()
            best = len(core)
            tie = None
        optima[frozenset(core)] += 1
        score = sum(len(first[1] & second[1]) for first, second in combinations((x, y, z), 2))
        candidate = score, (x[0], y[0], z[0])
        states[candidate[1]] = frozenset(core)
        if tie is None or candidate > tie:
            tie = candidate
    print("Best triple, distinct cores, selections, most frequent core", best,
          len(optima), optima.total(), optima.most_common(1))
    assert best == limit
    if line == SAVED:
        original_conflicts(distances, raw, optima)
        tour(states)
    print("Example maximizing triple with greatest pair sum", tie, tuple(map(word, tie[1])))
    for p in sorted(set.intersection(*(v[m] for v, m in zip(options, tie[1], strict=True)))):
        print("Rows", p, tuple(1+i for d in distances for i in range(13) if abs(p-a-i*step) == d))

    pairs = []
    for i, j in combinations(range(3), 2):
        scores = {(x, y): len(first & second) for x, first in options[i].items()
                  for y, second in options[j].items()}
        high = max(scores.values())
        winners = [key for key, value in scores.items() if value == high]
        pairs.append(winners)
        print("Pair maximum and choices", i, j, high, len(winners))

    def cost(selection):
        return sum(mask.bit_count() for mask in changes(selection))

    use = min(product(*pairs), key=cost)
    minimum = cost(use)
    patterns = Counter(changes(seq) for seq in product(*pairs) if cost(seq) == minimum)
    print("All minimum patterns", patterns)
    rows = [[i+1 for i in range(13) if m >> i & 1] for m in changes(use)]
    print("Minimum re-selections", minimum, "rows", rows, "masks", use)
    print("Words", [tuple(map(word, pair)) for pair in use])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    tables = read_hits(Path(sys.argv[1]), windows())
    for centers, ds in CASES:
        witness(centers, ds, tables[centers])
