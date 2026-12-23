"""All two-prime starts that yield exactly the thirteen desired new primes."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt

from gmpy2 import is_prime

from prime_thirteen_closure import FIRST, LAST, STEP, interval_primes, propagate, windows


def next_means(known):
    return {(p+q)//2 for p, q in combinations(known, 2)} - known


def layouts():
    # Two consecutive target means must be reachable in the dyadic lattice.
    # With no intermediate outside, both seeds are on the extended line.
    # The first mean is a target, then one seed pairs with it for another.
    # One seed is therefore at most 12 indices past its end and the gap <= 48.
    targets = set(range(FIRST, LAST+1, STEP))
    for gap in (16, 32):
        for i in range(13-gap, 0):
            j = i+gap
            if i+j < 0 or i+j > 24:
                continue
            depth, _ = propagate(FIRST+i*STEP, FIRST+j*STEP, targets, targets.__contains__)
            if depth:
                yield i, j, depth


def closed_panel():
    patterns = list(layouts())
    print("Seed layouts", patterns)
    strict = []
    exact = []
    examples = []
    for a, d in windows():
        targets = {a+i*d for i in range(13)}
        assert all(map(is_prime, targets))
        for i, j, depth in patterns:
            x, y = a+i*d, a+j*d
            if x < 3 or not (is_prime(x) and is_prime(y)):
                continue
            item = (a, d, x, y, depth)
            strict.append(item)
            possible = next_means(targets | {x, y})
            if any(map(is_prime, possible)):
                continue
            exact.append(item)
            examples.append((a, d, i, j))
    for label, rows in (("Target only", strict), ("Closed", exact)):
        print(label, len(rows), "windows", len({r[:2] for r in rows}),
              "depths", Counter(r[-1] for r in rows),
              "steps with exactly one factor 2", sum(d % 4 == 2 for a, d, *_ in rows))
        print("Digest", sha256(repr(sorted(rows)).encode()).hexdigest())
    print("Exact examples (a,d,i,j)", examples)
    return strict, exact


def dependencies(available, known, x, y, unit):
    """Follow all possible prime midpoint derivations for the missing indices."""
    allowed = {(p-x)//unit for p in available}
    reached = {(p-x)//unit for p in known}
    holes = allowed-reached
    parents = {m: [(p, 2*m-p) for p in sorted(allowed) if p < m and 2*m-p in allowed]
               for m in holes}
    # A missing average with no possible parents is impossible even with
    # the other missing values available. Repeat until every edge is supported.
    while True:
        removed = {m for m in holes if not parents[m]}
        if not removed:
            break
        holes -= removed
        for m in holes:
            parents[m] = [(p, q) for p, q in parents[m] if p not in removed and q not in removed]
    print("Self-supporting missing positions", sorted(holes))
    assert len(holes) == 13 and (y-x)//unit in reached
    assert parents[1976] == [(1969, 1983)]
    assert parents[1983] == [(1976, 1990)]
    # Without at least one of this pair neither can be generated first.
    for extra in (1983, 1976):
        given = reached | {extra}
        path = []
        while True:
            new = {m for m in holes-given if any(p in given and q in given
                                                  for p, q in parents[m])}
            if not new:
                break
            path.append(sorted(new))
            given |= new
        print("Inject", x+extra*unit, "rounds", path, "left", len(holes-given))
        assert (holes <= given) == (extra == 1976)


def saved(x, y):
    targets = set(range(FIRST, LAST+1, STEP))
    prime = interval_primes(x, y)
    known = {x, y}
    assert all(map(prime, known | targets))
    unit = gcd(y-x, STEP)
    assert unit % 4 == 2
    available = {p for p in range(x, y+1, unit) if prime(p)}
    counts, arrivals = [], []
    while True:
        new = {p for p in next_means(known) if prime(p)}
        if not new:
            break
        counts.append(len(new))
        if new & targets:
            arrivals.append((len(counts), sorted((p-FIRST)//STEP for p in new & targets)))
        known.update(new)
    assert targets <= known <= available
    holes = available-known
    assert all(2*mid-p not in known for mid in holes for p in known)
    print("Seed values, unit, total eligible, recovered", x, y, unit, len(available), len(known))
    print("New counts", counts, "arrival rows", arrivals)
    print("Missing indices", sorted((p-x)//unit for p in holes))
    if unit == 210:
        dependencies(available, known, x, y, unit)
    if unit == STEP:
        assert known == targets | {x, y}
        results = Counter()
        for p, q in combinations(sorted(known), 2):
            m = (p+q)//2
            results["target" if m in targets else "odd composite" if m % 2 else "even"] += 1
        print("Pair classifications", results)
        for p in sorted(next_means(known)):
            if p % 2:
                factor = next(k for k in range(3, isqrt(p)+1, 2) if p % k == 0)
                print("Blocked index, value, divisor", (p-FIRST)//STEP, p, factor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    closed_panel()
    saved(FIRST-8*STEP, FIRST+24*STEP)
    saved(14_900_023, 15_330_103)
