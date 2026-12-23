"""Select disjoint columns and verify primes, powers and all smaller exchanges."""

import csv
from itertools import combinations
from pathlib import Path
from sys import argv

from prime_thirteen_cubic_check import CENTER, DIAGONAL, FIRST, LAST, TARGET, powers, sieve


def partial(values):
    # The complement of a larger exchange has size at most six.
    centered = tuple(p-CENTER for p in values)
    return {(size, *powers(group)[:3])
            for size in range(2, 7) for group in combinations(centered, size)}


def select(path, flags):
    candidates = []
    seen = set()
    core_sizes = {}
    for text in path.read_text().splitlines():
        radius, *values = map(int, text.split())
        line = tuple(values)
        assert len(set(line)) == len(line) == 13 and sorted(line) == values
        assert line not in seen and not set(line).intersection(DIAGONAL)
        assert all(FIRST < n < LAST and flags[n-FIRST] for n in line)
        assert max(abs(a-b) for a, b in zip(line, DIAGONAL, strict=True)) == radius
        assert powers(line)[:3] == TARGET[:3] and powers(line)[3] != TARGET[3]
        core = tuple(n for n in line if 2*CENTER-n not in line)
        assert len(core) == 5
        core_sizes[core] = core_sizes.get(core, 0)+1
        seen.add(line)
        candidates.append((radius, line))
    assert candidates == sorted(candidates)
    print("Verified constructions, unique cores", len(candidates), len(core_sizes))
    if not candidates:
        return [DIAGONAL]
    print("Smallest radius", candidates[0][0])
    columns = [DIAGONAL]
    used = set(DIAGONAL)
    occupied = set(partial(DIAGONAL))
    fourths = {TARGET[3]}
    for radius, line in candidates:
        if used.intersection(line) or powers(line)[3] in fourths:
            continue
        signatures = partial(line)
        if not signatures.isdisjoint(occupied):
            continue
        used.update(line)
        fourths.add(powers(line)[3])
        occupied.update(signatures)
        columns.append(line)
        if len(columns) == 13:
            break
    return columns


def verify(columns, flags):
    if len(columns) != 13 or columns[0] != DIAGONAL:
        raise ValueError("Missing column or incorrect original")
    entries = set()
    fourths = set()
    for column in columns:
        if len(column) != 13 or sorted(column) != list(column):
            raise ValueError("Invalid column")
        for p in column:
            if p in entries or p < FIRST or p > LAST or not flags[p-FIRST]:
                raise ValueError("Invalid prime")
            entries.add(p)
        totals = powers(column)
        if totals[:3] != TARGET[:3] or totals[3] in fourths:
            raise ValueError("Invalid sums")
        fourths.add(totals[3])
    # Rebuild all nonempty proper subset moments in actual prime units.
    owners = {}
    for index, column in enumerate(columns):
        signatures = [(0,0,0,0)]
        for p in column:
            signatures.extend([(n+1,a+p,b+p*p,c+p*p*p) for n,a,b,c in signatures])
        assert len(signatures) == 8192
        for key in signatures[1:-1]:
            if owners.setdefault(key, index) != index:
                raise ValueError("Smaller exchange")
    print("Distinct primes, distinct fourth sums, proper signatures",
          len(entries), len(fourths), len(owners))


def controls(columns, flags):
    errors = 0
    duplicate = list(columns)
    duplicate[2] = columns[1]
    for changed in (columns[:-1], duplicate):
        try:
            verify(changed, flags)
        except ValueError:
            errors += 1
    existing = set().union(*columns)
    for wanted in (True, False):
        changed = list(columns)
        for n in range(columns[1][0]+1, columns[1][1]):
            if n not in existing and bool(flags[n-FIRST]) == wanted:
                changed[1] = (n, *columns[1][1:])
                break
        try:
            verify(changed, flags)
        except ValueError:
            errors += 1
    assert errors == 4
    print("Rejected damaged cases", errors)


def check_paths(columns, path):
    records = path.read_text().splitlines()
    assert len(records) == len(set(records))
    assert all(chr(65+i)*13 in records for i in range(13))
    through = [0]*4
    differences = {}
    for record in records:
        assert len(record) == 13 and all("A" <= c <= "M" for c in record)
        line = [columns[ord(c)-65][r] for r, c in enumerate(record)]
        totals = powers(line)
        assert totals[:2] == TARGET[:2]
        differences[record] = (totals[2]-TARGET[2], totals[3]-TARGET[3])
        for j in range(4):
            if totals[j] != TARGET[j]:
                break
            through[j] += 1
    print("Paths checked, matching squares, cubes, fourth", len(records), through[1:])
    assert through == [79, 79, 13, 1]
    mixed = [s for s in records if len(set(s)) > 1]
    assert min(len(set(s)) for s in mixed) == 6
    print("Fewest columns in a mixed path", next(s for s in mixed if len(set(s)) == 6))
    straight = [s for s in records if len(set(s)) == 1]
    assert all(differences[s][0] == 0 for s in straight)
    for pool, index in [(mixed, 0), (straight, 1), (records, 1)]:
        others = [s for s in pool if s != "A"*13]
        def collision(modulus):
            return next((s for s in others if differences[s][index] % modulus == 0), None)

        m = next(n for n in range(2, 1000) if collision(n) is None)
        digits = next(k for k in range(1, 30) if collision(10**k) is None)
        print("Rivals, exponent, least modulus, residue, previous collision, decimal digits",
              len(others), 3+index, m, TARGET[2+index] % m, collision(m-1), digits)
    print("Fourth mod 7 for columns", [powers(line)[3] % 7 for line in columns])


def main():
    flags = sieve()
    path = Path(argv[1])
    if len(argv) == 3:
        selected = select(path, flags)
        print("Disjoint columns", len(selected))
        if len(selected) != 13:
            return
        path = Path(argv[2])
        with path.open("w") as stream:
            csv.writer(stream, lineterminator="\n").writerows(zip(*selected, strict=True))
    with path.open() as stream:
        columns = list(zip(*[tuple(map(int, row)) for row in csv.reader(stream)], strict=True))
    verify(columns, flags)
    controls(columns, flags)
    if len(argv) == 4:
        assert argv[2] == "--paths"
        check_paths(columns, Path(argv[3]))
        return
    for line in columns:
        offsets = tuple(n-CENTER for n in line)
        core = tuple(n//6 for n in offsets if -n not in offsets)
        pairs = tuple(n//6 for n in offsets if n>0 and -n in offsets)
        radius = max(abs(x-y) for x,y in zip(DIAGONAL, line, strict=True))
        print(radius, core, pairs, powers(line)[3]-TARGET[3])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification")
    main()
