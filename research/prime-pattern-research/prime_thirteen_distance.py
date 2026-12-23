"""Exact order distances for all square-answer tables on 13 primes."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import perf_counter

from prime_thirteen_residues_check import ORIGINAL, PAIRS, ROWS, census, records, witnesses
from prime_thirteen_residues_cycle import four_tests

HERE = Path(__file__).resolve().parent


def permute(table, image):
    return sum(((table >> PAIRS.index((image[i], image[j]))) & 1) << k
               for k, (i, j) in enumerate(PAIRS))


def solve(tables):
    rows = []
    for table in tables:
        masks = [0]*13
        for k, (i, j) in enumerate(PAIRS):
            masks[i] |= ((table >> k) & 1) << j
        rows.extend(masks)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/'distance'
        run(['clang++', '-std=c++17', '-O3', '-Wall', '-Wextra', '-Werror',
             HERE/'prime_thirteen_distance.cpp', '-o', binary], check=True, timeout=30)
        start = perf_counter()
        data = ' '.join(map(str, rows + list(range(512))))
        result = check_output([binary], input=data, text=True, timeout=60)
        print('Permutation search seconds', perf_counter() - start)
    distances = []
    visited = improvements = 0
    for line in result.splitlines():
        source, seed, d, target, *image, nodes = map(int, line.split())
        assert source == len(distances) and 0 <= target < 512
        assert sorted(image) == list(ROWS) and image not in (list(ROWS), list(reversed(ROWS)))
        assert (tables[source] ^ permute(tables[target], image)).bit_count() == d <= seed
        visited += nodes
        improvements += d < seed
        distances.append(d)
    assert len(distances) == 512
    for i, d in enumerate(distances):
        reverse = tables.index(permute(tables[i], tuple(reversed(ROWS))))
        assert d == distances[reverse] == distances[511-i]
    print('Nodes, improvements over seeds', visited, improvements)
    return distances


def strongest(a, d):
    """The two residue rules for distance fourteen, evaluated on actual primes."""
    def square(x):
        return pow(x, a//2, a) == 1

    if a % 8 == 3 and d % 8 == 4:
        return square(3) and square(5) and not square(7)
    if a % 8 == 5 and d % 4 == 2:
        return not square(3) and square(5) and square(7) and not square(11)
    return False


def report(tables, distances, groups):
    grid = [(c, line) for c, lines in groups.items() for line in lines]
    endpoint = [c for c, line in grid if four_tests(*line)]
    both = set()
    for c, table in enumerate(tables):
        # Read the first and last three names against the other ten, both ways.
        for anchors in ((0, 1, 2), (10, 11, 12)):
            labels = {tuple((table >> PAIRS.index(pair)) & 1
                            for i in anchors for pair in ((i,j), (j,i)))
                      for j in ROWS if j not in anchors}
            if len(labels) < 10:
                break
        else:
            both.add(c)
    # Check the exact four-test criterion on one verified witness per table.
    examples = list(records('prime_thirteen_residues.csv', 'code,first,step'))
    selected = {c for c, a, d in examples if four_tests(a, d)}
    assert selected == both and len(both) == len(endpoint) == 16
    assert all(c in both for c in endpoint)
    highest = max(distances)
    assert highest == 14 and distances.count(highest) == 8
    assert all(strongest(a,d) == (distances[c] == highest) for c,a,d in examples)
    assert all(strongest(a,d) == (distances[c] == highest) for c,(a,d) in grid)
    assert sum(distances[c] == highest for c, _ in grid) == 11
    print('Table histogram', sorted(Counter(distances).items()))
    print('Grid histogram', sorted(Counter(distances[c] for c, _ in grid).items()))
    print('Both ends by table', sorted((c, distances[c]) for c in both))
    print('Both ends by grid line', sorted(Counter(distances[c] for c in endpoint).items()))
    print('Highest distance, codes', highest, [c for c in range(512) if distances[c] == highest])
    print('Highest in grid', sorted((a,d,c) for c,(a,d) in grid if distances[c] == highest))
    assert [c for c, line in grid if line == ORIGINAL] == [19]
    assert distances[19] == 10 and distances.count(0) == 102


def endpoint_ties(tables):
    # The separate clique enumeration checks completeness of these competitors.
    original = tables[19]
    left = permute(tables[293], tuple((i-1) % 13 for i in ROWS))
    right = permute(tables[408], tuple((i+1) % 13 for i in ROWS))
    nearest_same = original ^ tables[51]
    assert nearest_same.bit_count() == 4
    flips = set()
    triple = 0
    for endpoint, rival in ((0, left), (12, right)):
        delta = original ^ rival
        positions = [k for k, pair in enumerate(PAIRS) if delta >> k & 1]
        assert len(positions) == 10 and all(endpoint in PAIRS[k] for k in positions)
        print('Moved name, cells', endpoint+1, [(PAIRS[k][0]+1, PAIRS[k][1]+1) for k in positions])
        for choice in combinations(positions, 5):
            errors = sum(1 << k for k in choice)
            assert (delta ^ errors).bit_count() == 5
            assert (nearest_same ^ errors).bit_count() >= 5
            triple += (nearest_same ^ errors).bit_count() == 5
            flips.add(errors)
    assert len(flips) == 504 and triple == 56
    print('Ties, ties also matching code 51, five-flip sets', len(flips), triple, comb(156,5))


def ordered_prefixes(tables):
    for n in range(4, 14):
        primes = [p for p in (2, 3, 5, 7, 11) if p < n]
        mask = sum(1 << k for k, (i,j) in enumerate(PAIRS) if max(i,j) < n)
        prefixes = {t & mask for t in tables}
        assert len(prefixes) == 2**(4 + len(primes))
        if n < 8:
            continue
        gap = sum(1 << k for k, (i,j) in enumerate(PAIRS)
                  if max(i,j) < n and abs(i-j) == primes[-1])
        bound = 2*(n-primes[-1])
        assert gap.bit_count() == bound and all(t ^ gap in prefixes for t in prefixes)
        for x, y in combinations(prefixes, 2):
            assert x ^ y == gap or (x ^ y).bit_count() > bound
        print('Fixed order, length, tables, unique nearest distance', n, len(prefixes), bound)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable the distance checks')
    data = witnesses()
    report(data, solve(data), census(data))
    endpoint_ties(data)
    ordered_prefixes(data)
