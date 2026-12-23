"""Follow the two deciding pairs through their midpoints and the seventh prime."""

from collections import Counter
from itertools import permutations
from math import isqrt

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_directions import FIRST, ROWS, STEP, windows


def path(first, step, h):
    return tuple(first+2*i*step+x for i, x in enumerate((h, 0, -h, 0, h, 0, -h)))


def check(first, step, h):
    values = path(first, step, h)
    gaps = tuple(v-u for u, v in zip(values, values[1:]))
    outer, inner = 2*step-h, 2*step+h
    assert gaps == (outer, outer, inner, inner, outer, outer)
    assert all(u+v == 2*values[3] for u, v in zip(values, reversed(values)))
    assert all(all(p % q for q in range(2, isqrt(p)+1)) for p in values)
    if (first, step) == (FIRST, STEP) and abs(h) <= 444:
        print("Path, gaps", values, gaps)


def independent(first, step, limit):
    """Intersect two sets of signed offsets around each of the two triple midpoints."""
    offsets = range(-limit, limit+1)
    common = set(offsets)-{0}
    for r in (2, 10):
        middle = first+r*step
        assert is_prime(middle)
        left = {h for h in offsets if is_prime(middle-2*step+h)}
        right = {h for h in offsets if is_prime(middle+2*step-h)}
        common &= left & right
    assert is_prime(first+6*step)
    return common


def cycles(first, step, h):
    """Check every phase and direction of the earlier three-column pattern."""
    for order in permutations((-h, 0, h)):
        missed = [r+1 for r in ROWS if not is_prime(first+r*step+order[r % 3])]
        if len(missed) <= 1:
            yield order, missed


def main():
    stats = Counter()
    both = []
    joint = []
    six = []
    totals = Counter()
    for first, step in windows():
        original = (first, step) == (FIRST, STEP)
        assert all(fmpz(first+r*step).is_prime() for r in ROWS)
        limit = STEP//2-1 if original else 444
        found = set()
        for h in range(-limit, limit+1):
            if h == 0:
                continue
            if abs(h) <= 6:
                outer = path(first, step, h)[::2]
                count = sum(fmpz(n).is_prime() for n in outer)
                stats[abs(h), count] += 1
            if h % 6:
                continue
            if all(fmpz(v).is_prime() for v in path(first, step, h)[::2]):
                found.add(h)
        assert found == independent(first, step, limit)
        if original:
            print("Original signed h", sorted(found, key=abs))
            for h in found:
                check(first, step, h)
        selected = {h for h in found if abs(h) <= 444}
        totals[len(selected)] += 1
        for h in sorted(selected):
            if abs(h) == 6:
                six.append((first, step, h))
                if not original:
                    check(first, step, h)
            for order, missed in cycles(first, step, abs(h)):
                joint.append((first, step, h, order, missed))
        if {6, 444} <= {abs(h) for h in selected}:
            both.append((first, step, sorted(selected, key=abs)))
    print("Four outer points by displacement", sorted(stats.items()))
    print("Complete at six", six)
    print("Through 444, paths per window", sorted(totals.items()), "paths",
          sum(n*count for n, count in totals.items()))
    print("At both 6 and 444", both)
    print("At least twelve in the cycle", joint)
    assert stats.total() == 596*12 and sum(totals.values()) == 596


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    main()
