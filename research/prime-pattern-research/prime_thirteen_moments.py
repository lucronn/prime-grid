"""Which prime pairs can replace the six on either side of 15,113,803?"""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_directions import FIRST, STEP, windows

CENTER = FIRST + 6*STEP
ROWS = range(1, 7)
LIMIT = STEP//2 - 1
UNIT = 2310
ORIGINAL = tuple(i*STEP//UNIT for i in ROWS)
NEAREST = (654, 246, -216, -624, 396, 0)
ALL_NEW = (24, 1686, 1386, -834, -330, -444)


def offsets(h):
    return tuple(-x for x in reversed(h)) + (0,) + h


def line(c, step, h):
    return tuple(c + i*step + x for i, x in zip(range(-6, 7), offsets(h), strict=True))


def sums(values, degree=5):
    return tuple(sum(n**k for n in values) for k in range(1, degree+1))


def prime(n):
    return n >= 2 and bool(fmpz(n).is_prime())


def radius(h):
    return max(map(abs, h))


def pair_choices(c, step, bound):
    """Endpoints are > 3 throughout this scan, so only multiples of six can work."""
    assert c - 6*step - bound > 3 and 2*bound < step
    top = bound - bound % 6
    return {i: [h for h in range(-top, top+1, 6)
                if prime(c-i*step-h) and prime(c+i*step+h)] for i in ROWS}


def matches(step, choices, left, right):
    """Join changes in squared distances, preserving every equal subtotal."""
    costs = {i: [(h*(2*i*step+h), h) for h in choices[i]] for i in ROWS}
    table = defaultdict(list)
    for parts in product(*(costs[i] for i in left)):
        table[sum(x for x, _ in parts)].append(tuple(h for _, h in parts))
    for parts in product(*(costs[i] for i in right)):
        for start in table.get(-sum(x for x, _ in parts), ()):
            h = [0]*6
            for i, x in zip(left, start, strict=True):
                h[i-1] = x
            for i, (_, x) in zip(right, parts, strict=True):
                h[i-1] = x
            yield tuple(h)


def original():
    choices = pair_choices(CENTER, STEP, LIMIT)
    print("Pair choices and combinations", list(map(len, choices.values())),
          prod(map(len, choices.values())))
    target = sums(line(CENTER, STEP, (0,)*6))
    print("Original power sums", target)
    results = defaultdict(list)
    moved = {i: [h for h in choices[i] if h] for i in ROWS}
    for n in range(1, 5):
        for active in combinations(ROWS, n):
            results[n].extend(matches(STEP, moved, active[:2], active[2:]))
    near = {i: [h for h in choices[i] if abs(h) <= 3000] for i in ROWS}
    for h in matches(STEP, near, (1, 2, 3), (4, 5, 6)):
        n = sum(x != 0 for x in h)
        if n >= 5:
            results[n].append(h)
    for n, group in sorted(results.items()):
        print("Pairs changed, radius searched, hits", n, LIMIT if n <= 4 else 3000, len(group))
        if not group:
            continue
        least = min(map(radius, group))
        best = [h for h in group if radius(h) == least]
        print("Minimum, minimizers", least, best)
        for h in group:
            values = line(CENTER, STEP, h)
            actual = sums(values)
            assert all(is_prime(v) for v in values)
            assert actual[:3] == target[:3] and actual[3] != target[3]
            if h in best:
                print("Primes", values, "change in fourth", actual[3]-target[3])
    assert [len(results[i]) for i in ROWS] == [0, 0, 0, 10, 2, 23]
    for n, winner in ((5, NEAREST), (6, ALL_NEW)):
        assert [h for h in results[n] if radius(h) <= radius(winner)] == [winner]

    # Preserve all seven pixels at once. The other three pairs are unrestricted.
    paths = sorted((x for x in choices[2] if x and -x in choices[6]), key=abs)
    assert len(paths) == 14
    completions = []
    for x in paths:
        fixed = {**choices, 2: [x], 4: [0], 6: [-x]}
        completions.extend(matches(STEP, fixed, (1, 2, 4, 6), (3, 5)))
    print("Seven-prime displacements and completions", paths, completions)


def independent(c, step, bound):
    """Match actual squares from alternating rows via all prime offsets, including odd."""
    options = {}
    for i in ROWS:
        mid = c+i*step
        options[i] = [(v*v + (2*c-v)**2, v-mid) for v in range(mid-bound, mid+bound+1)
                      if is_prime(v) and is_prime(2*c-v)]

    def triples(a, b, d):
        for x, y, z in product(options[a], options[b], options[d]):
            yield x[0]+y[0]+z[0], (x[1], y[1], z[1])

    target = sum((c+j*step)**2 for j in range(-6, 7) if j)
    by_sum = defaultdict(list)
    for partial, h in triples(2, 4, 6):
        by_sum[partial].append(h)
    return {(a, b, d, e, f, g) for partial, (a, d, f) in triples(1, 3, 5)
            for b, e, g in by_sum.get(target-partial, ())}


def compare():
    bound = radius(ALL_NEW)
    visited = 0
    leaders = []
    for first, step in windows():
        assert first - bound > 3 and step % 6 == 0
        if bound**2 < 2*step:
            continue
        visited += 1
        c = first + 6*step
        choices = pair_choices(c, step, bound)
        found = set(matches(step, choices, (1, 2, 3), (4, 5, 6)))
        assert found == independent(c, step, bound)
        found.remove((0,)*6)
        if found:
            counts = Counter(sum(x != 0 for x in h) for h in found)
            print("First, step, changes", first, step, sorted(counts.items()))
            leaders.extend((radius(h), first, step, h) for h in found)
    print("Windows requiring search", visited)
    for detail in sorted(leaders):
        print("Three sums", detail)


def fourth_shapes():
    """Allow repetitions and zero. Distances below are in units of 2310."""
    for modulus in (2, 3, 5, 25, 7, 11):
        # Normalize distances by the invertible center for each prime power.
        squares = {a*a % modulus for a in range(modulus) if gcd(1-a*a, modulus) == 1}
        states = {(0, 0, False)}
        for _ in ROWS:
            states = {((s+t) % modulus, (q+t*t) % modulus, moved or t != 0)
                      for s, q, moved in states for t in squares}
        assert ((0, 0, True) in states) == (modulus == 5)
    second = sum(y**2 for y in ORIGINAL)
    fourth = sum(y**4 for y in ORIGINAL)
    bound = isqrt(isqrt(fourth))
    table = defaultdict(list)
    for t in combinations_with_replacement(range(bound+1), 3):
        s = sum(y*y for y in t)
        q = sum(y**4 for y in t)
        if 2*s <= second and 2*q <= fourth:
            table[s, q].append(t)
    answers = []
    for t in combinations_with_replacement(range(bound+1), 3):
        s = sum(y*y for y in t)
        q = sum(y**4 for y in t)
        for u in table.get((second-s, fourth-q), ()):
            if u[-1] <= t[0]:
                answers.append(u+t)
    assert ORIGINAL in answers and len(set(answers)) == len(answers) == 18
    assert all(min(t) and len(set(t)) == 6 for t in answers)
    return sorted(answers)


def compare_fourth():
    shapes = fourth_shapes()
    counts = Counter()
    misses = Counter()
    for first, step in windows():
        c = first + 6*step
        original = sums(line(c, step, (0,)*6))
        for t in shapes:
            if t == ORIGINAL:
                continue
            values = (c,) + tuple(c + sign*y*(step//13) for y in t for sign in (-1, 1))
            assert sums(values) == original
            bad = [v for v in values if not prime(v)]
            assert bad == [v for v in values if v < 2 or not is_prime(v)]
            counts[13-len(bad)] += 1
            if len(bad) == 1:
                misses[t] += 1
                assert any(bad[0] % p == 0 for p in range(2, isqrt(bad[0])+1))
            if first == FIRST and step == STEP:
                print("Shape, primes, composite positions", t, 13-len(bad), bad)
    assert counts.total() == 596*17 and counts[13] == 0
    print("Scaled scores", sorted(counts.items()))
    print("One miss", sorted(misses.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    original()
    compare()
    compare_fourth()
