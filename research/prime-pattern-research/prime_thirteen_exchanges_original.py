"""Minimum number of divisor primes ruling out every ideal six-swap on the saved line."""

from collections import Counter, defaultdict
from math import isqrt

from flint import fmpz

from prime_thirteen_directions import FIRST, STEP
from prime_thirteen_norm import distances, norm, pairs, triples


def all_swaps():
    for old in triples(STEP):
        for new in distances(norm(*old[:2])):
            if old == new:
                continue
            for pivot in range(old[-1]//STEP, 13-old[-1]//STEP):
                yield tuple(sorted(pairs(FIRST+pivot*STEP, new)))


def independent_swaps():
    # Solve (2v+u)^2=4Q-3u^2 without a prime factor restriction or wheel.
    for a in range(1, 3):
        for b in range(a+1, 7-a):
            target = (a*a+a*b+b*b)*STEP**2
            for u in range(1, isqrt((target-1)//3)+1):
                disc = 4*target - 3*u*u
                root = isqrt(disc)
                if root*root != disc or (root-u) % 2:
                    continue
                v = (root-u)//2
                if (u, v) == (a*STEP, b*STEP):
                    continue
                assert 0 < u < v and u*u+u*v+v*v == target
                for j in range(a+b, 13-a-b):
                    mid = FIRST+j*STEP
                    yield (mid-u-v, mid-v, mid-u, mid+u, mid+v, mid+u+v)


def divisors(n):
    factors = set()
    value = n
    for p in range(2, isqrt(n)+1):
        if p*p > value:
            break
        if value % p == 0:
            factors.add(p)
            while value % p == 0:
                value //= p
    if value > 1:
        factors.add(value)
    assert factors == {int(p) for p, _ in fmpz(n).factor()}
    return factors - {n}


def covers(rows, budget):
    # Any cover must include one of the divisors of the chosen swap.
    if not rows:
        yield ()
        return
    if not budget:
        return
    for p in sorted(min(rows, key=len)):
        for rest in covers([row for row in rows if p not in row], budget-1):
            yield tuple(sorted((p, *rest)))


def by_columns(columns, full, budget):
    # Enumerate in order of decreasing coverage, bounding each suffix
    # by both the union and the sum of its largest remaining sizes.
    primes = sorted(columns, key=lambda p: (-columns[p].bit_count(), p))
    masks = [columns[p] for p in primes]
    suffix = [0]*(len(masks)+1)
    for i in reversed(range(len(masks))):
        suffix[i] = suffix[i+1] | masks[i]

    def cover(left, first, k):
        if not left:
            yield ()
            return
        if not k or left & ~suffix[first]:
            return
        for i in range(first, len(masks)):
            if left & ~suffix[i] or k*masks[i].bit_count() < left.bit_count():
                break
            if left & masks[i]:
                for tail in cover(left & ~masks[i], i+1, k-1):
                    yield tuple(sorted((primes[i], *tail)))

    return set(cover(full, 0, budget))


def main():
    swaps = sorted(all_swaps())
    assert swaps == sorted(independent_swaps()) and len(swaps) == len(set(swaps)) == 112
    columns = defaultdict(int)
    histogram, cutoffs = Counter(), Counter()
    rows = []
    for i, new in enumerate(swaps):
        factors = [divisors(n) for n in new]
        histogram[sum(not ds for ds in factors)] += 1
        row = set.union(*factors)
        cutoffs[min(row)] += 1
        for p in row:
            columns[p] |= 1 << i
        if min(row) >= 83:
            print("Survivor through 79", new, factors)
        rows.append(row)
    assert max(cutoffs) == 83 and cutoffs[83] == 1
    assert max(histogram) == 4 and histogram[4] == 5
    found = set(covers(rows, 8))
    assert found == by_columns(columns, (1 << len(rows))-1, 8)
    assert len(found) == 132 and all(len(s) == 8 for s in found)
    assert all(not row.isdisjoint(s) for row in rows for s in found)
    essential = set.intersection(*(set(s) for s in found))
    small = sorted(s for s in found if max(s) <= 83)
    assert essential == {7, 13, 53} and len(small) == 4
    print("Prime counts", sorted(histogram.items()), "first blockers", sorted(cutoffs.items()))
    print("Divisors, covers, essential, through 83", len(columns), len(found), sorted(essential), small)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
