"""Count exact reconstructions of subsets of the 13-prime line."""
from collections import Counter, defaultdict
from math import comb
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from prime_thirteen_residues_orders import VERTICES, direct_matrix, reordered, witnesses

HERE = Path(__file__).resolve().parent


def enumerate_maps(tables):
    data = ' '.join(str(2*tables[c][i][j] + tables[c][j][i])
                    for c in range(512) for i in VERTICES for j in VERTICES)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'missing'
        run(['clang++', '-std=c++17', '-O3', '-Wall', '-Wextra', '-Werror',
             HERE / 'prime_thirteen_missing.cpp', '-o', binary], check=True, timeout=30)
        lines = check_output([binary], input=data, text=True, timeout=45).splitlines()
    assert len(lines) == 8192 - 14
    for line in lines:
        mask, maps, full, same, other, code, *image = map(int, line.split())
        kept = tuple(i for i in VERTICES if mask >> i & 1)
        translations = 13 - (kept[-1] - kept[0])
        assert maps == translations + other and full >= maps + same - 1
        assert (code == -1 and not image) == (other == 0)
        if other:
            assert len(kept) == len(set(image)) == len(image) and image[0] < image[1]
            assert len({j-i for i, j in zip(kept, image)}) > 1
            assert all(tables[19][i][j] == tables[code][u][v]
                       for i, u in zip(kept, image) for j, v in zip(kept, image))
        yield kept, maps, full, same, other, code, image


def test_additions(groups, table):
    """After a unique placement, all possible new slots are read off the full table."""
    full = {kept: count for rows in groups.values() for kept, _, count, *_ in rows}
    failures = []
    for kept, count in full.items():
        if count != 1:
            continue
        hidden = [i for i in VERTICES if i not in kept]
        fingerprints = {i: tuple((table[i][j], table[j][i]) for j in kept) for i in hidden}
        for i in hidden:
            fit = [j for j in hidden if fingerprints[i] == fingerprints[j]]
            assert full[tuple(sorted((*kept, i)))] == len(fit)
            if len(fit) > 1:
                failures.append((tuple(j+1 for j in kept), i+1, tuple(j+1 for j in fit)))
    bases = {(1,2,4,5,7,11,13), (1,2,5,7,8,11,13), (1,2,4,5,7,8,11,13)}
    assert set(failures) == {(base, i, (6,12)) for base in bases for i in (6,12)}
    different = [i+1 for i in VERTICES if i not in (5,11) and
                 (table[5][i], table[i][5]) != (table[11][i], table[i][11])]
    assert different == [3,9,10]
    assert all(table[5][k-1] == table[k-1][5] == 1 and
               table[11][k-1] == table[k-1][11] == 0 for k in different)
    print('Additions with multiple possible slots', failures)


def closest_six(groups, tables):
    best = min(r[2] for r in groups[6])
    kept, = (r[0] for r in groups[6] if r[2] == best)
    assert best == 4 and kept == (0, 1, 5, 7, 9, 12)
    visible = reordered(tables[19], kept)
    for image in (kept, (0, 9, 5, 7, 1, 12)):
        codes = [c for c, t in tables.items() if reordered(t, image) == visible]
        assert sorted(codes) == [19, 81]
    print('Closest six, codes', [i+1 for i in kept], sorted(codes))


def main():
    tables = witnesses()
    assert tables[19] == direct_matrix(14_933_623, 30_030)
    groups = defaultdict(list)
    for kept, *result in enumerate_maps(tables):
        groups[len(kept)].append((kept, *result))

    print('Visible, subsets, translations only, fixed slots complete, unique map, unique full, min maps, min full')
    for n in sorted(groups, reverse=True):
        rows = groups[n]
        assert len({r[0] for r in rows}) == comb(13, n)
        print(n, len(rows), sum(r[4] == 0 for r in rows), sum(r[3] == 1 for r in rows),
              sum(r[1] == 1 for r in rows), sum(r[2] == 1 for r in rows),
              min(r[1] for r in rows), min(r[2] for r in rows))
        if n >= 10:
            print('Maps, completions', sorted(Counter(r[1:3] for r in rows).items()))

    first = max(n for n, rows in groups.items() if any(r[4] for r in rows))
    rivals = [r for r in groups[first] if r[4]]
    print('First changes in relative positions', first, len(rivals))
    for kept, maps, full, same, other, code, image in rivals[:20]:
        print('Removed', [i+1 for i in VERTICES if i not in kept],
              'counts', maps, full, same, other, 'rival', code, [j+1 for j in image])
    minimum = min(n for n, rows in groups.items() if any(r[2] == 1 for r in rows))
    unique = [r[0] for r in groups[minimum] if r[2] == 1]
    assert minimum == 7 and len(unique) == 37 and first == 10 and len(rivals) == 4
    assert all(k[0] == 0 and k[-1] == 12 for k in unique)
    print('Minimal unique sets', minimum, len(unique))
    print('Viewer masks', [sum(1 << i for i in kept) for kept in unique])
    test_additions(groups, tables[19])
    closest_six(groups, tables)


if __name__ == '__main__':
    main()
