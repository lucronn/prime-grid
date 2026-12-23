"""Local tests for consecutive prime pairs at the 30,030 grid spacing."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

STEP = 30_030
WHEEL = (2, 3, 5, 7, 11, 13)
STARTS = (13_064_633, 713_747_849_123)


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


EXTRA = tuple(p for p in range(17, 100) if prime(p))
SMALL = WHEEL + tuple(p for p in EXTRA if p <= 31)


def allowed(p, gap, height):
    """Direct translations at one prime, including primes of the step."""
    return [a for a in range(p) if all((a + i*STEP + x) % p
                                       for i in range(height) for x in (0, gap))]


def bound(p, gap):
    # At a prime outside the wheel the forbidden row indices form two
    # marks on a circle. The longest run between them omits both marks.
    shift = gap * pow(STEP, -1, p) % p
    return max(shift, p - shift) - 1


def translate(residues):
    period = prod(residues)
    start = sum(r * (period // p) * pow(period // p, -1, p)
                for p, r in residues.items()) % period
    assert all(start % p == r for p, r in residues.items())
    return start + period, period


def witness(gap, height, wheel, choices):
    residues = {p: wheel % p for p in WHEEL}
    start, period = translate({**residues, **choices})
    divisors = []
    for i in range(height):
        left = start + i*STEP
        assert gcd(left*(left + gap), period) == 1
        for x in range(1, gap):
            least = next(p for p in sorted(residues.keys() | choices.keys())
                         if (left + x) % p == 0)
            assert least < left + x
            divisors.append(least)
    return start, period, max(divisors)


def wheel_classes(gap):
    by_holes = Counter()
    closed = []
    for a in range(STEP):
        if gcd(a*(a + gap), STEP) != 1:
            continue
        holes = tuple(x for x in range(1, gap) if gcd(a + x, STEP) == 1)
        by_holes[holes] += 1
        if not holes:
            closed.append(a)

    # A second count uses gaps of the periodic list of wheel survivors.
    survivors = [n for n in range(STEP) if gcd(n, STEP) == 1]
    assert closed == [a for a, b in zip(survivors, survivors[1:] + [STEP + 1], strict=True)
                      if b - a == gap]
    return by_holes, closed


def ceilings():
    assert prod(WHEEL) == STEP
    for gap, expected in zip(range(2, 13, 2), (12, 8, 11, 15, 13, 9), strict=True):
        height = min(bound(p, gap) for p in EXTRA if p <= 31)
        assert height == expected
        for p in SMALL:
            for h in range(2, 18):
                assert bool(allowed(p, gap, h)) == (p in WHEEL or h <= bound(p, gap))
        assert not any(all(prime(a + i*STEP + x)
                           for i in range(height) for x in (0, gap))
                       for a in range(1, 32))
        eligible, closed = wheel_classes(gap)
        classes = {p: allowed(p, gap, height) for p in SMALL}
        assert all(classes.values()) and closed
        forcing = []
        center = (height - 1)*(STEP // 2) + gap // 2
        for p, values in classes.items():
            if len(values) == 1:
                if (values[0] + center) % p == 0:
                    forcing.append(p)
                else:
                    assert p == 2
        choices = {p: values[0] for p, values in classes.items() if p not in WHEEL}
        a, period, cutoff = witness(gap, height, closed[0], choices)
        assert (a + center) % prod(forcing) == 0 and cutoff <= 13
        assert period == prod(SMALL)
        blockers = [p for p in SMALL if not allowed(p, gap, height + 1)]
        print("Gap, height, blockers, center factors, eligible, closed",
              gap, height, blockers, forcing, eligible.total(), len(closed))


def wheel_eight():
    holes, closed = wheel_classes(8)

    def survive(offsets):
        return prod(p - len({x % p for x in (0, 8, *offsets)}) for p in WHEEL)

    # Inclusion and exclusion gives the number having exactly these holes.
    # The middle offset 4 always has a divisor 3.
    sites = {2, 6}
    counts = {}
    for k in range(3):
        for subset in combinations(sorted(sites), k):
            counts[subset] = sum((-1)**j * survive(subset + other)
                                 for j in range(3 - k)
                                 for other in combinations(sites.difference(subset), j))
    assert counts == holes
    cutoffs = Counter(max(next(p for p in WHEEL if (a + x) % p == 0)
                          for x in range(1, 8)) for a in closed)
    small = [a for a in closed if (a + 2) % 5 == 0 and (a + 6) % 7 == 0]
    mirror = {(-a - 8) % STEP for a in small}
    assert set(small).isdisjoint(mirror) and mirror.issubset(closed)
    assert len(mirror) + len(small) == cutoffs[7]
    assert {a % 210 for a in small} == {113} and {a % 210 for a in mirror} == {89}
    matches = [a for a in small if a % 2730 == STARTS[0] % 2730]
    assert all(n % STEP in matches for n in STARTS)
    assert len(matches) == 9 and len(small) == 11*len(matches)
    assert all(n % 2730 == 1583 for n in STARTS)
    print("Uncovered sites, cutoffs, same orientation, same mod 2730",
          counts, dict(cutoffs), len(small), len(matches))


def reflected_rows():
    height = 15
    shift = 7*STEP + 4
    classes = {p: allowed(p, 8, height) for p in EXTRA if p <= 29}
    forced = [p for p in classes if len(classes[p]) == 1]
    assert forced == [17, 19, 29]
    modulus = prod(forced)
    assert all((classes[p][0] + shift) % p == 0 for p in forced)
    assert 7*3*modulus < shift and 9*3*modulus - 8*STEP - 4 > 29
    for row, distance in ((4, 2), (8, 4)):
        for sign in (-1, 1):
            outer = sign*(row*STEP + distance)
            inner = sign*(row*STEP - distance)
            assert gcd(outer, modulus) == 17
            assert gcd(inner, modulus) == 19*29
    # Verify the full count over one period by visiting just the multiples
    # of the forced center divisor, independently of the CRT product.
    period = STEP * prod(classes)
    eligible = closed = 0
    for center in range(0, period, 3*modulus):
        start = center - shift
        if any(gcd((start + i*STEP)*(start + i*STEP + 8), period) != 1
               for i in range(height)):
            continue
        eligible += 1
        if all(gcd(start + i*STEP + x, period) > 1
               for i in range(height) for x in range(1, 8)):
            closed += 1
    assert eligible == 1485*len(classes[23]) and closed == 394*len(classes[23])
    print("Height 15 classes, period, eligible, closed", classes, period, eligible, closed)


def large_divisors(n):
    """Distinct factors outside D of a nonzero site difference."""
    result = set()
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            if d > 13:
                result.add(d)
            while n % d == 0:
                n //= d
    if n > 13:
        result.add(n)
    return result


def excluded(height):
    endpoints = [i*STEP + x for i in range(height) for x in (0, 8)]
    column = [i*STEP + 2 for i in range(height)]
    candidates = set().union(*(large_divisors(abs(y - 2)) for y in endpoints))
    blocked = {p for p in candidates
               if all(any((x - y) % p == 0 for y in endpoints) for x in column)}
    # Independently enumerate divisors of the last site's differences.
    last = set()
    for y in endpoints:
        distance = abs(y - column[-1])
        for d in range(1, isqrt(distance) + 1):
            if distance % d == 0:
                last.update((d, distance // d))
    assert blocked == {p for p in last if p > 13 and prime(p)
                       and {x % p for x in column} <= {y % p for y in endpoints}}
    prediction = set()
    for k in range(1, height // 4 + 1):
        for sign in (-1, 1):
            prediction.update(large_divisors(k*STEP + 2*sign))
    assert blocked == prediction
    for p in blocked:
        offsets = range(1, 8) if STEP % p in (1, p - 1) else (4, 6)
        assert {(i*STEP + x) % p for i in range(height) for x in offsets} <= {
            y % p for y in endpoints}
        for y in endpoints:
            start = p - y
            if start > 0:
                assert any(not prime(start + z) for z in endpoints)
    assert (59 in blocked) == (height >= 8)
    if height in (7, 9):
        a = STARTS[0] if height == 7 else STARTS[1]
        hits = [(i, x) for i in range(height) for x in range(9)
                if (a + i*STEP + x) % 59 == 0]
        if height == 9:
            assert not hits
        print("Rows and offsets divisible by 59", height, hits)
    if height % 4 == 0:
        print("Excluded factors of offsets +2 and +6", height, sorted(blocked))
    return blocked


def minimum_cutoff(height, blocked):
    # With no wheel divisor for column +2, each extra prime can cover
    # at most one of its rows. Reflection gives the same bound for +6.
    fixed = set()
    free = 0
    choices = {}
    edges = [[] for _ in range(height)]
    for p in EXTRA:
        starts = allowed(p, 8, height)
        assert starts and p > height
        choices[p] = starts[0]
        if len(starts) > 1 and p not in blocked:
            free += 1
        for i in range(height):
            if (-2 - i*STEP) % p in starts:
                edges[i].append(p)
                if len(starts) == 1:
                    fixed.add(i)
        assert (p not in blocked) == any(p in row for row in edges)
        if len(fixed) + free >= height:
            break
    assert len(fixed) + free == height
    lower = p

    # Find a distinct small prime for each uncovered row. If this fails
    # the counting bound alone was too weak to identify the minimum.
    taken = {}

    def assign(row, seen):
        for divisor in edges[row]:
            if divisor in seen:
                continue
            seen.add(divisor)
            if divisor not in taken or assign(taken[divisor], seen):
                taken[divisor] = row
                return True
        return False

    assert all(assign(i, set()) for i in range(height))
    for p, i in taken.items():
        choices[p] = (-2 - i*STEP) % p
    wheel = next(a for a in range(STEP)
                 if gcd(a*(a + 2)*(a + 8), STEP) == 1
                 and gcd((a + 6), STEP) > 1)
    start, period, cutoff = witness(8, height, wheel, choices)
    assert gcd(start + 2, STEP) == 1 and cutoff == lower
    assert period == prod(q for q in range(2, cutoff + 1) if prime(q))
    assert not any(all(prime(a + i*STEP + x) for i in range(height) for x in (0, 8))
                   for a in range(1, cutoff + 1))
    print("Height, cutoff, residue, period", height, cutoff, start - period, period)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    ceilings()
    wheel_eight()
    reflected_rows()
    for height in range(2, 16):
        blocked = excluded(height)
        if height in (7, 9, 13, 15):
            minimum_cutoff(height, blocked)
