"""Independent all-pattern verification by canonical subtable classes."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from prime_thirteen_missing import enumerate_maps
from prime_thirteen_residues_check import PAIRS, ROWS, census, witnesses

HERE = Path(__file__).resolve().parent


def classes(tables):
    rows = []
    for table in tables:
        masks = [0]*13
        for k, (i, j) in enumerate(PAIRS):
            masks[i] |= (table >> k & 1) << j
        rows.extend(masks)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/'classes'
        run(['clang++', '-std=c++17', '-O3', '-Wall', '-Wextra', '-Werror',
             HERE/'prime_thirteen_missing_check.cpp', '-o', binary], check=True, timeout=30)
        lines = check_output([binary], input=' '.join(map(str, rows)), text=True, timeout=65)
    original = {}
    counts = {}
    for line in lines.splitlines():
        kind, *fields = line.split()
        key, *values = map(int, fields)
        if kind == 'subset':
            assert key not in original
            original[key], = values
        else:
            assert kind == 'size' and len(values) == 512 and key not in counts
            counts[key] = values
    return counts, original


def check_subsets(tables, original):
    matrices = []
    for table in tables:
        cells = [[0]*13 for _ in ROWS]
        for k, (i, j) in enumerate(PAIRS):
            cells[i][j] = table >> k & 1
        matrices.append(cells)
    # Recover the complete list of invisible bits for each set of fixed slots.
    distinct = Counter()
    for kept, _, full, same, *_ in enumerate_maps(matrices):
        slots = sum(1 << i for i in kept)
        assert original.pop(slots) == full
        if len(kept) < 7:
            continue
        gaps = [(i, j-i) for i, j in combinations(kept, 2)]
        free = sum(all(g != h for _, g in gaps) for h in (7, 11))
        free += sum(not any(i % 2 == r and g in (2, 6, 8, 10) for i, g in gaps)
                    for r in (0, 1))
        mask = sum(1 << k for k, (i, j) in enumerate(PAIRS) if i in kept and j in kept)
        count = len({t & mask for t in tables})
        assert count == 512 >> free and same == 1 << free
        distinct[len(kept), count] += 1
    assert not original
    print('Fixed positions by (size, distinct answers)', sorted(distinct.items()))


def compare_six_and_twelve(tables, windows):
    """Use both directions, independently of the formula for the four constraints."""
    position = {pair: k for k, pair in enumerate(PAIRS)}
    by_difference = Counter()
    matching = []
    for code, table in enumerate(tables):
        def bit(i, j):
            return (table >> position[i-1, j-1]) & 1

        delta = {}
        for k in range(1, 14):
            if k in (6, 12):
                continue
            delta[k] = bit(k, 6) ^ bit(k, 12)
            assert delta[k] == bit(6, k) ^ bit(12, k)
        assert delta[4] == 0 and delta[5] == delta[13] and delta[7] == delta[11]
        assert delta[2] == delta[7] ^ delta[8]
        changed = tuple(k for k, value in delta.items() if value)
        by_difference[changed] += 1
        if changed == (3, 9, 10):
            matching.append(code)
    assert len(by_difference) == 128 and set(by_difference.values()) == {4}
    assert matching == [19, 81, 430, 492]
    print('Same distinguishing positions, codes and windows', [(c, windows[c]) for c in matching])


def main():
    tables = witnesses()
    windows = census(tables)
    counts, original = classes(tables)
    assert len(original) == 8192-14 and len(counts) == 12
    check_subsets(tables, original)
    compare_six_and_twelve(tables, windows)
    assert all(not any(counts[n]) for n in range(2, 7))
    assert counts[7][19] == 37 and max(counts[7]) == 100
    assert sum(bool(v) for v in counts[7]) == 208
    print('Visible, subsets, codes with a unique subset, windows with one, maximum, original, better codes, better windows')
    for size in range(2, 14):
        values = counts[size]
        assert all(0 <= v <= comb(13, size) for v in values)
        assert values == values[::-1]
        grid = [values[c] for c, lines in windows.items() for _ in lines]
        print(size, comb(13, size), sum(v > 0 for v in values), sum(v > 0 for v in grid),
              max(values), values[19], sum(v > values[19] for v in values),
              sum(v > values[19] for v in grid))
        if size in (5, 6, 7) and max(values):
            top = [c for c, v in enumerate(values) if v == max(values)]
            print('Maximizers', top)
            print('Top windows', sorted((a,d,c) for c in top for a,d in windows[c])[:12])


if __name__ == '__main__':
    main()
