"""Check six-prime exchanges at every prime denominator dividing a recorded step.

Use the pinned environment in prime_thirteen_powers.md with assertions enabled.
Each output row gives first, step, prime denominator, six removed row indices
and six new row numerators. Both row coordinates start at the first term.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt
from sys import stderr

from prime_thirteen_directions import windows
from prime_thirteen_exchanges_four import (
    DENOMINATORS, ROWS, fifth_change, instantiate, moments, profiles, radius,
    small_obstructions, valid,
)
from prime_thirteen_moments import prime
from prime_thirteen_norm import distances, norm, pairs, triples
from structure import primes_through


@cache
def split_profiles(p):
    """Normalize one nonzero root to 1 before finding every split sextic."""
    if p <= 5:
        return ()
    # Newton's identities give X^6 + aX + b. After scaling a root to 1
    # we have b = -a-1, and the quotient by X-1 is 1+X+...+X^5+a.
    # The root 1 is doubled exactly when a=-6. Every other repeated root
    # also has multiplicity two since the second derivative is nonzero.
    buckets = defaultdict(list)
    for r in range(2, p):
        value = (pow(r, 6, p)-1)*pow(r-1, -1, p) % p
        buckets[value].append(r)
        if (6*r**5-value) % p == 0:
            buckets[value].append(r)
    buckets[1].append(0)
    buckets[6].append(1)
    found = set()
    for roots in buckets.values():
        if len(roots) != 5:
            continue
        normalized = (1, *roots)
        assert all(value % p == 0 for value in moments(normalized))
        for scale in range(1, p):
            found.add(tuple(sorted((x*scale) % p for x in normalized)))
    return tuple(sorted(found))


def targets():
    by_moments = defaultdict(list)
    for removed in combinations(ROWS, 6):
        by_moments[moments(tuple(i-6 for i in removed))].append(removed)
    return by_moments


def choose_positions(first, step, p, counts, admitted):
    # The bound is from the whole altered set of thirteen. In particular
    # it includes row -1 and row 13, even when the input is inside the grid.
    mid = first + 6*step
    unit = step // p
    limit = radius(p)
    choices = [[] for _ in range(p)]
    tested = passed = 0
    for y in range(-limit, limit+1):
        if y % p == 0 and abs(y) <= 6*p:
            continue
        tested += 1
        n = mid + unit*y
        if prime(n) or n in admitted:
            choices[y % p].append((y, y*y, y**3, y**4))
            passed += 1
    counts["positions"] += tested
    counts["primes"] += passed
    return choices


def halves(classes, choices, moduli, sign):
    p2, p3, p4 = moduli
    first_tie = classes[0] == classes[1]
    last_tie = classes[1] == classes[2]
    for a, b, c in product(*(choices[r] for r in classes)):
        if first_tie and a[0] >= b[0]:
            continue
        if last_tie and b[0] >= c[0]:
            continue
        key = (sign*(a[1]+b[1]+c[1]) % p2,
               sign*(a[2]+b[2]+c[2]) % p3,
               sign*(a[3]+b[3]+c[3]) % p4)
        yield key, (a[0], b[0], c[0])


def search(first, step, p, old, counts, admitted=()):
    assert step % p == 0
    patterns = split_profiles(p)
    counts["window-denominators"] += 1
    counts["profiles"] += len(patterns)
    if not patterns:
        return
    choices = choose_positions(first, step, p, counts, admitted)
    moduli = p**2, p**3, p**4
    for pattern in patterns:
        if any(len(choices[r]) < pattern.count(r) for r in pattern):
            continue
        counts["fillable"] += 1
        visited = 0
        left = defaultdict(list)
        for key, points in halves(pattern[:3], choices, moduli, 1):
            visited += 1
            left[key].append(points)
        for key, right in halves(pattern[3:], choices, moduli, -1):
            visited += 1
            for points in left.get(key, ()):
                if pattern[2] == pattern[3] and points[-1] >= right[0]:
                    continue
                counts["lifts"] += 1
                centered = points + right
                # The first sum is already fixed mod p by the full profile.
                sums = moments(centered)
                divisors = (p, *moduli)
                assert all(x % d == 0 for x, d in zip(sums, divisors, strict=True))
                target = tuple(x//d for x, d in zip(sums, divisors, strict=True))
                for removed in old.get(target, ()):
                    inserted = tuple(sorted(y + 6*p for y in centered))
                    shape = p, removed, inserted
                    assert valid(shape)
                    yield shape
        counts["halves"] += visited


def norm_reference(lines):
    """Regenerate all 21 earlier five-power hits, including composite denominators."""
    known = set()
    for first, step in lines:
        for removed in triples(step):
            span = removed[-1] // step
            for radii in distances(norm(*removed[:2])):
                if radii == removed:
                    continue
                for row in range(span, 13-span):
                    pivot = first + row*step
                    new = pairs(pivot, radii)
                    if not all(map(prime, new)):
                        continue
                    unit = gcd(step, *radii)
                    indices = tuple(sorted((n-first)//step for n in pairs(pivot, removed)))
                    numerators = tuple(sorted((n-first)//unit for n in new))
                    shape = step//unit, indices, numerators
                    assert valid(shape) and fifth_change(shape) == 0
                    known.add((first, step, *shape))
    assert len(known) == len({hit[:2] for hit in known}) == 21
    return known


def check_hit(hit):
    first, step, p, removed, inserted = hit
    old, new = instantiate(first, step, (p, removed, inserted))
    line = {first+i*step for i in ROWS}
    altered = (line-set(old)) | set(new)
    assert len(altered) == 13 and len(line & altered) == 7
    assert moments(line) == moments(altered)
    for n in new:
        assert n >= 2 and all(n % d for d in range(2, isqrt(n)+1))
    return new


def controls(old):
    small_obstructions()
    for p in DENOMINATORS:
        assert set(split_profiles(p)) == set(profiles(p))
    first, step = 14_933_623, 30_030
    planted = 13, (6, 7, 8, 10, 11, 12), (80, 86, 111, 123, 148, 154)
    bad = 15_118_423, 15_275_503
    assert all(x % 17 == 0 for x in bad)
    for accepted in ((), bad[:1], bad[1:], bad):
        found = set(search(first, step, 13, old, Counter(), admitted=accepted))
        assert (planted in found) == (accepted == bad)


def main():
    old = targets()
    controls(old)
    lines = list(windows())
    assert len(lines) == len(set(lines)) == 596
    divisors = primes_through(1489)
    counts = Counter()
    used = set()
    found = []
    for first, step in lines:
        assert all(prime(first+i*step) for i in ROWS)
        remaining = step
        for p in divisors:
            if remaining % p:
                continue
            used.add(p)
            while remaining % p == 0:
                remaining //= p
            for shape in search(first, step, p, old, counts):
                found.append((first, step, *shape))
        assert remaining == 1
    hits = set(found)
    assert len(hits) == len(found)
    additions = {check_hit(hit) for hit in hits}
    known = norm_reference(lines)
    expected = {hit for hit in known if hit[2] in used}
    assert expected <= hits
    assert (17_746_277, 6_726_720, 13) in {hit[:3] for hit in hits}
    print("Windows, denominators, largest, distinct profiles", len(lines), len(used),
          max(used), sum(len(split_profiles(p)) for p in used), file=stderr)
    print("Candidate counts", dict(counts), file=stderr)
    print("Hits, windows, distinct insertions, denominators", len(hits),
          len({hit[:2] for hit in hits}), len(additions),
          sorted(Counter(hit[2] for hit in hits).items()), file=stderr)
    print("Known, prime denominator, outside scope, new, four only", len(known),
          len(expected), len(known-expected), len(hits-known),
          sum(fifth_change(hit[2:]) != 0 for hit in hits), file=stderr)
    print("Outside scope denominators", sorted(Counter(hit[2] for hit in known-expected).items()),
          file=stderr)
    for first, step, p, removed, inserted in sorted(hits):
        print(first, step, p, *removed, *inserted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
