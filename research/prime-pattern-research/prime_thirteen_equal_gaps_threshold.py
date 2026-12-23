"""Independent integer elimination and comparisons for all 596 marked windows."""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
import sys

from flint import fmpz, fmpz_mat

from prime_thirteen_directions import FIRST, STEP, windows
from prime_thirteen_holdout_check import prime


def differences(values):
    groups = defaultdict(list)
    for low, high in combinations(range(len(values)), 2):
        groups[values[high]-values[low]].append((low, high))
    return groups


def constraints(values, groups):
    rows = {}
    for gap, pairs in groups.items():
        if len(pairs) == 1:
            continue
        # Equality between consecutive pairs, rather than a common pivot.
        equations = []
        for (i, j), (k, l) in zip(pairs, pairs[1:]):
            row = [0]*len(values)
            row[i] -= 1
            row[j] += 1
            row[k] += 1
            row[l] -= 1
            equations.append(row)
        rows[gap] = equations
    return rows


def eliminate(rows):
    pivots = {}
    for row in rows:
        while any(row):
            j = next(i for i, v in enumerate(row) if v)
            if j not in pivots:
                pivots[j] = row
                break
            other = pivots[j]
            row = [other[j]*x-row[j]*y for x,y in zip(row, other, strict=True)]
            scale = gcd(*row)
            if scale > 1:
                row = [x//scale for x in row]
    return len(pivots)


def rank(rows):
    return fmpz_mat(rows).rank() if rows else 0


def smallest(rows, target, allowed, maximum):
    best = []
    for size in range(1, maximum+1):
        examined = 0
        for chosen in combinations(allowed, size):
            if sum(len(rows[g]) for g in chosen) < target:
                continue
            examined += 1
            equations = [r for g in chosen for r in rows[g]]
            if rank(equations) == target:
                assert eliminate(equations) == target
                best.append(chosen)
        print("Class count, tested after bound, spanning", size, examined, len(best))
        if best:
            return best
    return []


def original(values, rows, groups):
    frequent = sorted(g for g in rows if len(groups[g]) >= 13)
    assert frequent == [6, STEP, 2*STEP, 3*STEP, 4*STEP, 5*STEP]
    for m in (2, 13, 14):
        equations = [r for g in rows if len(groups[g]) >= m for r in rows[g]]
        assert eliminate(equations) == rank(equations) == (28 if m == 14 else 31)
    best = smallest(rows, 31, frequent, len(frequent))
    print("Smallest within six", best)
    short = smallest(rows, 31, sorted(rows), len(best[0])-1)
    print("Smaller from all", len(short), short[:10])

    # The upper-right label on row one occurs in none of the five
    # highest-frequency classes. Move it to the following prime.
    index = values.index(FIRST+6)
    replacement = next(p for p in range(values[index]+1, values[index+1]) if prime(p))
    changed = values.copy()
    changed[index] = replacement
    assert prime(replacement) and changed == sorted(set(changed))
    for gap in frequent[1:]:
        assert all(changed[j]-changed[i] == gap for i,j in groups[gap])
    print("Counterexample", replacement,
          Counter(changed[j]-changed[i] for i,j in groups[6]))


def triple(groups, d):
    return tuple(len(groups.get(k, ())) for k in (2, 6, d))


def count_clues(path):
    choices = {}
    with open(path) as stream:
        for line in stream:
            if not line.startswith("T "):
                continue
            n, q, start = map(int, line.split()[1:])
            values = [start+i*STEP+x for i in range(13) for x in range(-6, 7)
                      if fmpz(start+i*STEP+x).is_prime()]
            counts = triple(differences(values), STEP)
            assert len(values) == n and counts[1] == q
            choices[start] = counts
    target = (7, 13, 19)
    assert [s for s, counts in choices.items() if counts == target] == [FIRST]
    for i, s in enumerate((320057, 248953, 127487)):
        # The middle example came from the first three million starts.
        # It need not occur in the list restricted by density or gap six.
        marks = [v for row in range(13) for v in range(s+row*STEP-6, s+row*STEP+7) if prime(v)]
        c = triple(differences(marks), STEP)
        assert [k for k in range(3) if c[k] != target[k]] == [i]
        print("Omit", i, "rival", s, c, len(marks))
    print("Increases by six with >=13 middle", [(s, c) for s,c in choices.items()
          if c[1] >= 13 and c[0]+6 == c[1] == c[2]-6])


def main():
    histogram = {g: Counter() for g in range(1, 13)}
    thresholds = Counter()
    examples = defaultdict(list)
    for start, d in windows():
        masks = []
        values = []
        for row in range(13):
            bits = 0
            for offset in range(-6,7):
                n = start+row*d+offset
                isp = prime(n)
                assert isp == bool(fmpz(n).is_prime())
                if isp:
                    bits |= 1 << (offset+6)
                    values.append(n)
            masks.append(bits)
        groups = differences(values)
        x, y, z = triple(groups, d)
        if x+6 == y == z-6:
            examples["increases by six"].append((start, d, (x,y,z)))
        for gap, counts in histogram.items():
            n = len(groups.get(gap, ()))
            assert n == sum((m & (m >> gap)).bit_count() for m in masks)
            counts[n] += 1
            if gap == 6 and n >= 13:
                examples["at least 13"].append((start, d, n))
        rows = constraints(values, groups)
        full, at13, at14 = [rank([eq for gap in rows if len(groups[gap]) >= m for eq in rows[gap]])
                            for m in (2, 13, 14)]
        assert at14 <= at13 <= full
        thresholds[at13 == full, at14 == full] += 1
        if at13 == full and at14 < full:
            examples["threshold 13"].append((start, d, len(values), full, at14))
        if (start, d) == (FIRST, STEP):
            original(values, rows, groups)
    assert sum(thresholds.values()) == 596
    print("Complete at thirteen, fourteen", thresholds)
    for name, entries in examples.items():
        print(name, len(entries), entries[:12])
    for gap, counts in histogram.items():
        print("Gap, maximum, ties, exactly thirteen", gap, max(counts), counts[max(counts)], counts[13])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep verification enabled")
    main()
    count_clues(sys.argv[1])
