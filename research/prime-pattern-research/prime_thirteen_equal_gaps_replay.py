"""Independent overlap and span replay of the saved equal-gap F records."""
from collections import Counter
from itertools import permutations
from math import isqrt
import sys


ORIGINAL = (14_933_623, 30_030, 6, -2)
LIMIT = 536_838_145


def original_labels():
    # The viewer numbers rows from one. Recover the marks by trial division.
    start, step, _, _ = ORIGINAL
    labels = {}
    for row in range(1, 14):
        for x in range(-6, 7):
            p = start + (row - 1) * step + x
            if all(p % factor for factor in range(2, isqrt(p) + 1)):
                labels[p] = (row, x)
    assert len(labels) == 35
    return labels


def gap_equations(labels):
    # Write x = 6b - 2c, c in {0, 1}. Then v = A + (row-1)D + bh + ct.
    # Compare the coefficients of every ordered gap symbolically, so each
    # equality holds for every input record, even when the order changes.
    coefficients = {}
    for p, (row, x) in labels.items():
        b, remainder = divmod(x + 2, 6)
        c = int(remainder == 0)
        assert x == 6 * b - 2 * c
        coefficients[p] = (row - 1, b, c)
    gaps = {}
    for p, q in permutations(labels, 2):
        delta = tuple(y - x for x, y in zip(coefficients[p], coefficients[q]))
        assert gaps.setdefault(q - p, delta) == delta
    print("Signed differences and repeated comparisons", len(gaps), 35 * 34 - len(gaps))
    return list(coefficients.values())


def replay(path):
    labels = original_labels()
    original = list(labels)
    center = [j for j, (_, x) in enumerate(labels.values()) if x == 0]
    coefficients = gap_equations(labels)
    seen = set()
    spans = []
    overlap = Counter()
    usage = Counter()
    occurrences = {p: [] for p in labels}
    increasing = decreasing = retained = 0
    with open(path, encoding="ascii") as records:
        for line in records:
            if line.startswith("O "):
                continue
            kind, *fields = line.split()
            assert kind == "F"
            params = tuple(map(int, fields))
            assert params not in seen
            seen.add(params)
            a, d, h, t = params
            values = [a + r*d + b*h + c*t for r, b, c in coefficients]
            ordered = sorted(values)
            assert 1 <= ordered[0] and ordered[-1] <= LIMIT and len(set(values)) == 35
            spans.append((ordered[-1] - ordered[0], params))
            increasing += values == ordered
            decreasing += values == ordered[::-1]
            retained += all(values[i] == original[i] for i in center)
            if params == ORIGINAL:
                assert values == original
            shared = labels.keys() & values
            overlap[len(shared)] += 1
            usage.update(shared)
            for p in shared:
                # Only the primes appearing seven times need their history.
                if usage[p] <= 7:
                    site = labels[original[values.index(p)]]
                    movement = max(abs(y - x) for y, x in zip(values, original))
                    occurrences[p].append((movement, params, site))

    print("Distinct, increasing, decreasing, same center labels",
          len(seen), increasing, decreasing, retained)
    print("Shared prime counts", sorted(overlap.items()))
    assert (len(seen), increasing, decreasing, retained) == (106_033, 50, 45, 80)
    assert ORIGINAL in seen and overlap[35] == 1
    assert max(k for k in overlap if k < 35) == 23 and overlap[23] == 8
    spans.sort()
    print("Minimum and runner-up by diameter", spans[:2])
    assert spans[0] == (360_372, ORIGINAL)
    assert spans[1] == (3_437_410, (14_933_623, 30_030, 6, 3_107_068))
    assert spans[2][0] > spans[1][0]

    print("Uses anywhere, in original label order", [(p, usage[p]) for p in original])
    singles = [p for p in original if usage[p] == 1]
    print("Unique to the original", singles)
    assert len(singles) == 11
    rare, = [p for p in original if usage[p] == 7]
    rivals = sorted(item for item in occurrences[rare] if item[1] != ORIGINAL)
    assert len(rivals) == 6
    print("Prime, original (row, offset)", rare, labels[rare])
    print("Rivals by maximum label movement, (A,D,h,t), new (row,offset)")
    for item in rivals:
        print(*item)
    print("Closest", [item for item in rivals if item[0] == rivals[0][0]])


if __name__ == "__main__":
    if len(sys.argv) != 2 or not __debug__:
        raise SystemExit("Pass the records path and run with assertions enabled")
    replay(sys.argv[1])
