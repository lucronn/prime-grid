"""Run the one-entry search and verify the complete lifted lists."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from subprocess import run
from sys import argv

from prime_thirteen_four import CENTER, LIMIT, LINE, ORIGINAL, PERIOD, UNIT, marginals, prime, sums


def profiles():
    rows, cols = marginals()
    rows = [s for s in rows if max(Counter(s).values()) <= 4]
    cols = [s for s in cols if max(Counter(s).values()) <= 2]
    assert (len(rows), len(cols)) == (27, 12)
    return rows, cols


def search(command):
    rows, cols = profiles()
    positions = [i for i in range(-LIMIT, LIMIT+1) if i % PERIOD and prime(CENTER+UNIT*i)]
    assert len(positions) == 530
    data = [[len(positions), len(rows), len(cols)], positions, *rows, *cols]
    run(command, input="".join(" ".join(map(str, r))+"\n" for r in data),
        text=True, check=True)


def read(path):
    values = [tuple(map(int, s.split())) for s in Path(path).read_text().splitlines()]
    assert values and len(set(values)) == len(values)
    return sorted(values)


def shifted_example(primes):
    """Check the last square match in ordinary units and relative to row ten."""
    step = PERIOD*UNIT
    pivot = CENTER+3*step
    target = sums(primes, 4)
    differences = [a-b for a, b in zip(target, sums(LINE, 4), strict=True)]
    assert differences == [0, 0, 36*step**3, 144*pivot*step**3]
    shifted = [sums(tuple(p-pivot for p in row), 4) for row in (primes, LINE)]
    assert shifted[0][3] == shifted[1][3]
    print("Disjoint survivor", primes, "pivot", pivot, "shifted fourth", shifted[0][3])

    # Factor a change into a removed and an added triple of original entries.
    triples = {t: sums(t, 4) for t in combinations(LINE, 3)}
    moves = []
    for remove, before in triples.items():
        after = tuple(x+y for x, y in zip(before, differences, strict=True))
        for add, totals in triples.items():
            if totals == after:
                moves.append((remove, add))
    print("All triple replacements", moves)
    # Also allow arbitrary repetitions, including more than two of a prime.
    table = defaultdict(list)
    for left in combinations_with_replacement(LINE, 6):
        table[sums(left, 4)].append(left)
    matches = []
    for right in combinations_with_replacement(LINE, 7):
        key = tuple(x-y for x, y in zip(target, sums(right, 4), strict=True))
        for left in table.get(key, ()):
            if left[-1] <= right[0]:
                matches.append(left+right)
    print("Solutions in the original alphabet",
          [tuple((p-CENTER)//step for p in row) for row in matches])
    assert all(sums(row, 4) == target for row in matches)
    for remove, add in moves:
        repeated = tuple(sorted([p for p in LINE if p not in remove]+list(add)))
        assert repeated in matches


def check(first, second, keep):
    rows, cols = profiles()
    records = read(first)
    if second:
        assert records == read(second)
    target = sums(LINE, 4)
    solutions = []
    histogram = Counter()
    for record in records:
        assert len(record) == 13-keep and tuple(sorted(set(record))) == record
        assert all(abs(y) <= LIMIT and y % PERIOD for y in record)
        for y in record:
            value = CENTER+UNIT*y
            assert all(value % d for d in range(2, 4000))
        assert all(not v % PERIOD**k for k, v in enumerate(sums(record, 4), 1))
        full = record+(0,)*keep
        assert tuple(sorted(y % 11 for y in full)) in rows
        assert tuple(sorted(y % 13 for y in full)) in cols
        fixed = [(i,) for i in ORIGINAL] if keep else [()]
        best = 0
        for original in fixed:
            primes = tuple(sorted(CENTER+UNIT*y for y in record+original))
            comparisons = [a == b for a, b in zip(sums(primes, 4), target, strict=True)]
            n = comparisons.index(False) if False in comparisons else 4
            best = max(best, n)
            if not keep and n == 2:
                shifted_example(primes)
            if n == 4:
                solutions.append(primes)
        histogram[best] += 1
    print("Lifted lists, best matching prefix per list, answers", len(records),
          sorted(histogram.items()), solutions)
    print("First changed offsets", records[0])
    print("Own totals with center if required",
          sums([CENTER+UNIT*y for y in records[0]+(0,)*keep], 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification")
    if argv[1] == "check":
        check(argv[3], argv[4] if len(argv) > 4 else None, int(argv[2]))
    else:
        search(argv[1:])
