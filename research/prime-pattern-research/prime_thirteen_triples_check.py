"""Check the saved three-moment witnesses by trial division and integer powers."""

from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
from sys import argv


CENTER = 15_113_803
LINE = tuple(CENTER + i*30_030 for i in range(-6, 7))
UNIT = 390
LIMIT = 539
CSV_SHA256 = "4a660099446c4c5c12e39bc45356f490f0b7af4dc334bb51e6b5e9cd165ffae8"


@lru_cache(None)
def prime(value):
    return value >= 2 and all(value % divisor for divisor in range(2, isqrt(value)+1))


def powers(values):
    return tuple(sum(x**k for x in values) for k in range(1, 5))


def check_collision(fourths, reference):
    repeated = [sorted(rows) for rows in fourths.values() if len(rows) > 1]
    if len(repeated) != 1 or len(repeated[0]) != 2:
        raise ValueError("Expected exactly one pair sharing a fourth power sum")
    a, b = repeated[0]
    if a[:2] != (-462, -363) or b[:2] != (-462, -349):
        raise ValueError("Unexpected fourth-power pair")
    common = set(a).intersection(b)
    if common != {-462, -154}:
        raise ValueError("Expected only original rows 1 and 5 in common")
    print("Fourth-power pair, shared primes", a, b, sorted(CENTER+UNIT*y for y in common))
    for degree in (4, 5, 6):
        first, second = (sum((CENTER+UNIT*y)**degree for y in row) for row in (a, b))
        print("Power, sums A and B, difference A−B", degree, first, second, first-second)
        if degree == 4:
            if first != second or first == reference:
                raise ValueError("Fourth power sum check failed")
            print("Shared fourth power sum minus original", first-reference)
        elif first == second:
            raise ValueError(f"Unexpected match at degree {degree}")


def witness_lines(path):
    if path.suffix == ".html":
        page = path.read_text(encoding="utf-8")
        start = '<script id="witnesses" type="text/plain">'
        data = page.split(start, 1)[1].split("</script>", 1)[0]
        yield from data.strip().splitlines()
    else:
        with path.open(encoding="ascii") as data:
            yield from data


def verify(path):
    if not all(map(prime, LINE)):
        raise ValueError("Reference line contains a composite")
    target = powers(LINE)
    offsets = set()
    radii = defaultdict(list)
    inserted_radii = defaultdict(list)
    fourths = defaultdict(list)
    distinct = set()
    for number, line in enumerate(witness_lines(path), 1):
        row = tuple(map(int, line.split()))
        if len(row) != 13 or tuple(sorted(set(row))) != row or row in offsets:
            raise ValueError(f"Line {number}: wrong size, order or duplicate")
        radius = max(abs(row[0]), abs(row[-1]))
        if radius > LIMIT:
            raise ValueError(f"Line {number}: radius {radius} exceeds {LIMIT}")
        values = {CENTER + UNIT*y for y in row}
        if not all(map(prime, values)):
            raise ValueError(f"Line {number}: composite entry")
        triple = tuple(i for i, p in enumerate(LINE, 1) if p in values)
        if len(triple) != 3:
            raise ValueError(f"Line {number}: retained rows {triple}")
        actual = powers(values)
        if actual[:3] != target[:3] or actual[3] == target[3]:
            raise ValueError(f"Line {number}: invalid power sums")
        offsets.add(row)
        fourths[actual[3]].append(row)
        radii[triple].append(radius)
        inserted_radii[triple].append(max(abs(p-CENTER)//UNIT for p in values.difference(LINE)))
        distinct.update(values)

    # Each row in ascending numeric order, rows sorted as integer tuples.
    # CSV has no header, no spaces and a final LF.
    digest = sha256()
    for row in sorted(offsets):
        digest.update((",".join(map(str, row))+"\n").encode("ascii"))
    print("CSV SHA-256", digest.hexdigest())
    if digest.hexdigest() != CSV_SHA256:
        raise ValueError("Witness file does not match the saved census")
    print("Verified sets, distinct primes, triples", len(offsets), len(distinct), len(radii))
    expected = set(combinations(range(1, 14), 3))
    if len(offsets) != 10_638 or set(radii) != expected:
        raise ValueError(f"Mismatch in total or missing row triples {sorted(expected-set(radii))}")
    check_collision(fourths, target[3])

    counts = {triple: len(rs) for triple, rs in radii.items()}
    for n in (min(counts.values()), max(counts.values())):
        print("Witness count and one-based triples", n, sorted(t for t, k in counts.items() if k == n))
    nearest = {triple: min(rs) for triple, rs in radii.items()}
    complete = max(nearest.values())
    last = {t for t, r in nearest.items() if r == complete}
    if last != {t for t in expected if 1 in t or 13 in t}:
        raise ValueError("Last triples should be exactly those containing an endpoint")
    print("Coverage completed at radius, triples involving an endpoint", complete, len(last))
    insert_complete = max(min(rs) for rs in inserted_radii.values())
    print("Last triples by inserted radius", insert_complete,
          sorted(t for t, rs in inserted_radii.items() if min(rs) == insert_complete))
    all_counts = Counter(r for rs in radii.values() for r in rs)
    first_counts = Counter(nearest.values())
    thresholds = {min(all_counts), 5*77, 6*77, complete-1, complete, LIMIT,
                  insert_complete-1, insert_complete}
    print("Radius, sets, triples, min and max sets per triple, sets and triples counting only insertions")
    sets = triples = 0
    for radius in range(LIMIT+1):
        sets += all_counts[radius]
        triples += first_counts[radius]
        if radius in thresholds:
            full = [sum(r <= radius for r in rs) for rs in radii.values()]
            inserted = [sum(r <= radius for r in rs) for rs in inserted_radii.values()]
            print(radius, sets, triples, min(full), max(full), sum(inserted), sum(map(bool, inserted)))


if __name__ == "__main__":
    if len(argv) != 2:
        raise SystemExit("Usage: python3 prime_thirteen_triples_check.py WITNESSES.txt|VIEWER.html")
    verify(Path(argv[1]))
