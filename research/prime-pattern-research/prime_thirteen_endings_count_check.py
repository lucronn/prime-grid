"""Check the first permanent counts by an independent union of congruences."""
from collections import Counter, defaultdict
from math import gcd

from prime_thirteen_endings_check import classes, signed


def measure(items, whole):
    # A group consists of residue/period pairs, possibly overlapping.
    # Signed intersections implement inclusion-exclusion without expansion.
    weights = Counter()
    for b, v in sorted(items, key=lambda pair: pair[1]):
        changes = Counter({(b, v): 1})
        for (a, u), weight in weights.items():
            g = gcd(u, v)
            if (b-a)%g:
                continue
            common = u*(v//g)
            shift = (b-a)//g*pow(u//g, -1, v//g) % (v//g)
            x = a+u*shift
            assert x < common and x%v == b
            changes[x, common] -= weight
        weights.update(changes)
        for pair in changes:
            if not weights[pair]:
                del weights[pair]
    return sum((whole//period)*weight for (_, period), weight in weights.items())


def direct(h):
    all_rows, middle = set(), set()
    for center, profile, _ in signed():
        for record in classes(profile, h+1):
            all_rows.add(record)
            if center:
                middle.add(record)
    base = gcd(*(p for _, p in all_rows))
    assert base >= 1000
    for rows in (middle, all_rows):
        groups = defaultdict(list)
        for r, p in rows:
            groups[r%base].append((r, p))
        yield sum(measure(group, 10**h) for group in groups.values())


def counts(h):
    two, five = 2**(h//2), 5**(h//2)
    a, b = 2**((2*h+6)//3), 5**((2*h+3)//3)
    c, d = 2**((2*h+7)//3), 5**((2*h+2)//3)
    yield a*b + 146326 + (41200, 46400)[h%2]*two + (28176, 119120)[h%2]*five
    extra = c*d-min(a,c)*min(b,d)
    yield a*b + extra + 208836 + (53500, 61400)[h%2]*two + (35136, 151040)[h%2]*five


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for h in (23, 24, 25):
        actual = tuple(direct(h))
        overcount = tuple(x-y for x,y in zip(counts(h), actual))
        print(h+1, actual, overcount, flush=True)
        assert overcount == ((56, 88) if h == 23 else (0, 0))
