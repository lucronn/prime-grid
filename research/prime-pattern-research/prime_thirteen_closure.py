"""Two prime inputs, with prime averages permitted as later inputs."""

from collections import Counter
from hashlib import sha256
from math import isqrt
from sys import argv

from gmpy2 import is_prime

from prime_thirteen_directions import FIRST, STEP, windows
from structure import primes_through

LAST = FIRST + 12*STEP


def interval_primes(low, high):
    flags = bytearray([1]) * (high-low+1)
    assert low > isqrt(high)
    for p in primes_through(isqrt(high)):
        offset = -low % p
        flags[offset::p] = bytes(1+(high-low-offset)//p)
    return lambda value: flags[value-low]


def propagate(x, y, targets, prime, rounds=None):
    """Queue each unordered pair only in the round when first available."""
    values = [x, y]
    tested = {x, y}
    start = 0
    depth = 0
    while start < len(values) and (rounds is None or depth < rounds):
        end = len(values)
        depth += 1
        for i in range(start, end):
            for j in range(i):
                total = values[i] + values[j]
                if total % 4 != 2:
                    continue
                middle = total//2
                if middle in tested:
                    continue
                tested.add(middle)
                if prime(middle):
                    values.append(middle)
        if len(values) >= 15 and targets.issubset(values):
            return depth, len(values)
        start = end
    return None, len(values)


def saved_pairs(limit):
    """The odd part of the gap divides D, and every descendant is x mod 2g."""
    for g in range(1, STEP, 2):
        if STEP % g:
            continue
        gap = 2*g
        while gap <= 12*STEP:
            gap *= 2
        while gap <= 12*STEP + 2*limit:
            excess = gap - 12*STEP
            first = max(1, (excess-limit+2*g-1)//(2*g)) * (2*g)
            for left in range(first, min(excess, limit+1), 2*g):
                right = excess-left
                yield max(left, right), FIRST-left, LAST+right
            gap *= 2


def closest(limit):
    prime = interval_primes(FIRST-limit, LAST+limit)
    targets = set(range(FIRST, LAST+1, STEP))
    assert all(map(prime, targets))
    stages = Counter()
    best = []
    lengths = Counter()
    for radius, x, y in sorted(saved_pairs(limit)):
        if best and radius > best[0][0]:
            break
        stages["pairs"] += 1
        if not prime(x) or not prime(y):
            continue
        stages["both prime"] += 1
        if not prime((x+y)//2):
            continue
        stages["midpoint prime"] += 1
        depth, count = propagate(x, y, targets, prime)
        lengths[count] += 1
        if depth:
            best.append((radius, x, y, depth, count))
    print("Saved radius, x, y, rounds, closure size through completion", best)
    print("Saved stages", stages, "largest sizes", sorted(lengths.items())[-8:])
    return best


def by_round(a, d, rounds):
    """Reduce the common power-of-two denominator before requiring integer ticks."""
    for power in range(4, rounds+1):
        n = 1 << power
        for stride in range(1, (n-2)//12+1):
            if d % (2*stride):
                continue
            tick = d//stride
            for first in range(1, min(n-12*stride, (a-2)//tick+1)):
                if first % 2 == stride % 2 == 0:
                    continue
                x = a-first*tick
                y = x+n*tick
                if is_prime(x) and is_prime(y) and is_prime((x+y)//2):
                    yield x, y


def panel(rounds=8, direct=False):
    summary = Counter()
    saved = None
    leaders = {}
    hits = []
    for a, d in windows():
        targets = set(range(a, a+13*d, d))
        assert all(is_prime(n) for n in targets)
        prime = targets.__contains__ if direct else is_prime
        solutions = []
        for x, y in by_round(a, d, rounds):
            depth, count = propagate(x, y, targets, prime, rounds)
            if depth:
                solutions.append((depth, max(a-x, y-a-12*d), x, y, count))
                hits.append((a, d, x, y, depth))
        solutions.sort()
        best = solutions[0][0] if solutions else None
        summary[best] += 1
        if solutions:
            leaders.setdefault(best, (a, d, solutions[0], sum(s[0] == best for s in solutions)))
        if (a, d) == (FIRST, STEP):
            saved = solutions
    assert sum(summary.values()) == 596
    print("Only target averages", direct, "earliest round", summary)
    print("All successful pairs by depth", Counter(v[-1] for v in hits))
    print("Sorted solutions digest", sha256(repr(sorted(hits)).encode()).hexdigest())
    print("First at each depth", sorted(leaders.items()))
    print("Saved solutions", saved)
    return hits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if "--panel" in argv:
        panel()
        panel(direct=True)
    else:
        closest(2*STEP)
