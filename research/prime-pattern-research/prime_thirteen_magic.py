"""Check prime magic squares on the archived 13-term lines, including their grid geometry."""

from collections import Counter
from itertools import combinations, permutations
from math import gcd, isqrt, prod

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_directions import FIRST, STEP, windows
from structure import primes_through

ROWS = range(13)
PRIMES = tuple(primes_through(isqrt(536_838_145)))
WHEEL = prod(p for p in PRIMES if p <= 719)


def magic(c, a, b):
    return ((c+a, c-a-b, c+b), (c+b-a, c, c+a-b), (c-b, c+a+b, c-a))


def divisor(n):
    for p in PRIMES:
        if p*p > n:
            break
        if n % p == 0:
            return p
    return None


def verify(square):
    lines = list(square)+list(zip(*square, strict=True))
    lines.append([square[i][i] for i in range(3)])
    lines.append([square[i][2-i] for i in range(3)])
    assert {sum(line) for line in lines} == {3*square[1][1]}
    cells = frozenset(n for row in square for n in row)
    assert len(cells) == 9 and all(divisor(n) is None for n in cells)
    return cells


def position(value, first, step):
    row, col = divmod(value-first+step//2, step)
    return row, col-step//2


def on_line(first, step, bound):
    """Start with the two edge-midpoint distances and reconstruct the corners."""
    assert first-bound > 3 and first+12*step+bound <= 536_838_145
    assert step > 4*bound and bound % 6 == 0
    cells = {first+r*step+x for r in ROWS for x in range(-bound, bound+1, 6)
             if fmpz(first+r*step+x).is_prime()}
    found = []
    for r in ROWS:
        c = first+r*step
        assert c in cells
        pairs = {n-c for n in cells if n > c and 2*c-n in cells}
        for short, long in combinations(sorted(pairs), 2):
            a, b = (long-short)//2, (long+short)//2
            if a not in pairs or b not in pairs or a == short:
                continue
            ar, ax = position(a, 0, step)
            br, bx = position(b, 0, step)
            if ar*bx == br*ax:
                continue
            values = verify(magic(c, a, b))
            assert values <= cells
            radius = max(abs(position(n, first, step)[1]) for n in values)
            assert radius == abs(ax)+abs(bx)
            found.append((radius, r+1, a, b))
    assert len(found) == len(set(found))
    return sorted(found), cells


def local_sieve(bound, drift):
    """Sieve the complete numerical span and build squares from their grid vectors."""
    low = FIRST-bound
    high = FIRST+12*STEP+bound
    flags = bytearray([1])*(high-low+1)
    for p in range(2, isqrt(high)+1):
        first = -low % p
        flags[first::p] = bytes((high-low-first)//p+1)
    cells = {(r, x) for r in ROWS for x in range(-bound, bound+1)
             if flags[FIRST+r*STEP+x-low]}
    found = []
    for r, x in sorted(cells):
        if x and not drift:
            continue
        pairs = {(s-r, y-x) for s, y in cells
                 if (s, y) > (r, x) and (2*r-s, 2*x-y) in cells}
        for (i, u), (j, v) in combinations(sorted(pairs), 2):
            if i*v == j*u or (i+j, u+v) not in pairs or (j-i, v-u) not in pairs:
                continue
            a, b = i*STEP+u, j*STEP+v
            verify(magic(FIRST+r*STEP+x, a, b))
            found.append((abs(x)+abs(u)+abs(v), r+1, x, a, b))
    return sorted(found)


def sequence(radius):
    return tuple(permutations((-radius, 0, radius)))


def periodic(first, step, values):
    grid = sorted(position(n, first, step) for n in values)
    rows, offsets = zip(*grid, strict=True)
    consecutive = list(rows) == list(range(rows[0], rows[0]+9))
    repeats = consecutive and offsets == offsets[:3]*3 and sum(offsets[:3]) == 0
    if repeats:
        assert offsets[:3] in sequence(max(offsets))
    return consecutive, repeats


def breaks():
    pattern = (-444, 0, 444)
    for start, direction in ((2, -1), (12, 1)):
        r = start
        while True:
            n = FIRST+r*STEP+pattern[r % 3]
            p = divisor(n)
            if p:
                print("First break row, value, divisor", r+1, n, p)
                break
            r += direction
    for offsets in sequence(444):
        marks = {r*STEP for r in ROWS} | {r*STEP+offsets[r % 3] for r in ROWS}
        blocks = [p for p in PRIMES if p <= len(marks) and len({m % p for m in marks}) == p]
        print("Full 13 rows, offsets, local obstructions", offsets, blocks)


def paths(first, step, cells, bound):
    """Require one prime from each of the three columns in each cycle."""
    hits = []
    for radius in range(6, bound+1, 6):
        for offsets in sequence(radius):
            missed = []
            for r in ROWS:
                if first+r*step+offsets[r % 3] not in cells:
                    missed.append(r+1)
                    if len(missed) > 1:
                        break
            else:
                hits.append((first, step, offsets, tuple(missed)))
    return hits


def intersections(first, step, bound):
    """Use independent integer primality and intersect the signed row classes."""
    starts = range(6, bound+1, 6)
    choices = {}
    for sign in (-1, 1):
        for phase in range(3):
            rows = list(range(phase, 13, 3))
            alive = [{h for h in starts if is_prime(first+r*step+sign*h)} for r in rows]
            exact = set.intersection(*alive)
            almost = {h: rows[i]+1 for i in range(len(rows))
                      for h in set.intersection(*(alive[:i]+alive[i+1:]))-exact}
            choices[sign, phase] = exact, almost
    hits = []
    for left, right in permutations(range(3), 2):
        low, miss_left = choices[-1, left]
        high, miss_right = choices[1, right]
        possible = (low & high) | (low & miss_right.keys()) | (high & miss_left.keys())
        for h in possible:
            offsets = [0, 0, 0]
            offsets[left], offsets[right] = -h, h
            missed = tuple(group[h] for group in (miss_left, miss_right) if h in group)
            hits.append((first, step, tuple(offsets), missed))
    return hits


def summarize(hits):
    exact = []
    by_row = Counter()
    for first, step, pattern, missed in hits:
        trial = tuple(r+1 for r in ROWS if divisor(first+r*step+pattern[r % 3]))
        assert trial == missed
        if not missed:
            exact.append((first, step, pattern))
        else:
            by_row.update(missed)
    print("13-row paths", exact)
    print("12-row near misses, by row", by_row.total(), [by_row[r+1] for r in ROWS])
    return exact


def wider():
    bound = STEP//2-3
    cells = {FIRST+r*STEP+x for r in ROWS for x in range(-bound, bound+1, 6)
             if fmpz(FIRST+r*STEP+x).is_prime()}
    hits = paths(FIRST, STEP, cells, bound)
    assert sorted(hits) == sorted(intersections(FIRST, STEP, bound))
    print("Original through half a step, 12 or more", hits[:12])
    summarize(hits)


def side_counts(first, step, cells):
    # Each signed side position has two choices for the next two offsets.
    through13 = through719 = 0
    for r in ROWS:
        for h in range(-444, 445, 6):
            if not h:
                continue
            n = first+r*step+h
            if gcd(n, STEP) == 1:
                through13 += 2
                through719 += 2*(gcd(n, WHEEL) == 1)
    return Counter(all=2*13*148, through13=through13, through719=through719,
                   primes=2*(len(cells)-13))


def prediction(hits, baseline, completed):
    for omit in (False, True):
        reference, targets = Counter(), []
        for window, counts in baseline.items():
            if not omit or window != completed:
                reference.update(counts)
        for first, step, pattern, missed in hits:
            if omit and (first, step) == completed:
                continue
            for r in ROWS:
                dx = pattern[r % 3]
                if dx and (not missed or missed == (r+1,)):
                    targets.append(first+r*step+dx)
        print("All side choices, omit complete window", omit, reference)
        print("Hidden sides, unique, through 13, through 719, primes",
              len(targets), len(set(targets)), sum(gcd(n, STEP)==1 for n in targets),
              sum(gcd(n, WHEEL)==1 for n in targets), sum(divisor(n) is None for n in targets))


def census():
    samples = list(windows())
    assert len(samples) == len(set(samples)) == 596
    row_counts, minimums, patterns = Counter(), Counter(), Counter()
    unique, hits = set(), []
    ties, baseline = [], {}
    for first, step in samples:
        found, cells = on_line(first, step, 444)
        baseline[first, step] = side_counts(first, step, cells)
        if found:
            minimums[found[0][0]] += 1
            if found[0][0] == 444:
                ties.append((first, step, found))
        for radius, row, a, b in found:
            center = first+(row-1)*step
            values = frozenset(n for line in magic(center, a, b) for n in line)
            unique.add(values)
            row_counts[row] += 1
            patterns[periodic(first, step, values)] += 1
        found_paths = paths(first, step, cells, 444)
        assert sorted(found_paths) == sorted(intersections(first, step, 444))
        hits.extend(found_paths)
    print("On-line minimum <444, =444, >444", minimums.total()-minimums[444],
          minimums[444], len(samples)-minimums.total())
    print("Minimum exactly 444", ties)
    print("Squares, unique sets, centers", row_counts.total(), len(unique),
          [row_counts[r+1] for r in ROWS])
    print("Consecutive rows and repeating offsets", patterns)
    completed = summarize(hits)
    assert completed == [(118091917, 34864830, (0, -180, 180))]
    first, step, offsets = completed[0]
    prediction(hits, baseline, (first, step))
    assert first+12*step == max(a+12*d for a, d in samples)
    center = first+6*step
    path = {first+r*step+offsets[r % 3] for r in ROWS}
    assert {2*center-v for v in path} == path
    for delta in (step-180, 2*step+180):
        assert verify(magic(center, delta, 3*step)) <= path
    assert row_counts.total() == 838 and minimums.total() == 364 and minimums[444] == 2
    assert [row_counts[r+1] for r in ROWS] == [0, 8, 31, 74, 99, 154, 195, 141, 68, 38, 22, 8, 0]


def main():
    found, _ = on_line(FIRST, STEP, 720)
    assert found == [(size, r, a, b) for size, r, x, a, b in local_sieve(720, False)]
    print("All on-line centers through radius 720", found)
    off = local_sieve(150, True)
    print("Allowing drift through 150", off)
    radius, row, a, b = found[0]
    assert (radius, row, a, b) == (444, 8, 30474, 90090)
    c = FIRST+(row-1)*STEP
    square = magic(c, a, b)
    print("Magic sum", 3*c, "square", square)
    print("Positions", [(r+1, x) for r, x in sorted(position(n, FIRST, STEP) for n in verify(square))])
    breaks()
    census()
    wider()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    main()
