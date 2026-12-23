"""Find which partial square tables can be reordered with all values hidden."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from prime_thirteen_residues_check import PAIRS, witnesses


def matrix(packed):
    table = [[0]*13 for _ in range(13)]
    for bit, (i, j) in enumerate(PAIRS):
        table[i][j] = (packed >> bit) & 1
    return table


def signature(table, selected):
    labels = {}
    for j in range(13):
        if j in selected:
            continue
        label = ''.join(str(table[i][j]) + (str(table[j][i]) if len(selected) == 3 else '')
                        for i in selected)
        if label in labels:
            return None
        labels[label] = j
    outside = sum(1 << int(label, 2) for label in labels)
    inside = sum(table[i][j] << bit for bit, (i, j) in enumerate(permutations(selected, 2)))
    return outside, inside, labels


def matching(tables, wanted):
    records = defaultdict(list)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'rows'
        run(['clang++', '-O3', '-std=c++17', '-Wall', '-Wextra', '-Werror',
             Path(__file__).with_suffix('.cpp'), '-o', binary], check=True, timeout=30)
        data = ' '.join(str(x) for table in tables for row in table for x in row)
        result = check_output([binary], input=data.encode(), timeout=30)
    for line in result.splitlines():
        code, outside, inside, *selected = map(int, line.split())
        if outside in wanted:
            assert signature(tables[code], selected)[:2] == (outside, inside)
            records[outside].append((code, tuple(selected), inside))
    return records


def smallest(inside, records, size):
    """All masks below are on the k(k-1) cells between selected names."""
    mismatches = {inside ^ bits for _, _, bits in records}
    distinct = [(key, sel) for key, sel, bits in records if bits == inside]
    if len(distinct) != 2:
        return None
    mismatches.remove(0)
    for count in range(size*(size-1)+1):
        for picked in combinations(range(size*(size-1)), count):
            mask = sum(1 << bit for bit in picked)
            if all(delta & mask for delta in mismatches):
                matches = [(key, sel) for key, sel, bits in records if ((bits ^ inside) & mask) == 0]
                assert matches == distinct
                return picked
    raise AssertionError


def main():
    tables = list(map(matrix, witnesses()))
    source = 19
    clues = {}
    for size in range(2, 5):
        for selected in combinations(range(13), size):
            entry = signature(tables[source], selected)
            if entry:
                clues[selected] = entry
    assert Counter(map(len, clues)) == {3: 28, 4: 64}
    records = matching(tables, {s[0] for s in clues.values()})
    for size in (3, 4):
        stats = Counter()
        best = []
        for selected, (outside, inside, labels) in clues.items():
            if len(selected) != size:
                continue
            candidates = records[outside]
            exact = [(key, sel) for key, sel, bits in candidates if bits == inside]
            assert (source, selected) in exact and len(exact) >= 2
            picked = smallest(inside, candidates, size)
            if picked is None:
                stats['ambiguous'] += 1
                continue
            stats[len(picked)] += 1
            pairs = list(permutations(selected, 2))
            assert {sel for key, sel in exact} == {selected, tuple(12-i for i in selected)}
            best.append((len(picked), selected, [pairs[i] for i in picked],
                         len(candidates), exact, labels))
        # Different patterns can fit the same ordering. Count joint recovery here.
        expected = {3: {0: 2, 1: 5, 2: 1, 'ambiguous': 20},
                    4: {1: 1, 2: 9, 3: 16, 4: 3, 'ambiguous': 35}}
        assert stats == expected[size]
        print('Selected, additional questions for pattern and order, examples', size, stats)
        for item in sorted(best)[:3]:
            print(item)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable checks')
    main()
