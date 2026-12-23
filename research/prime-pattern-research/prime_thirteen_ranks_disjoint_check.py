"""Independent same-step disjoint check by bounding and enumerating slopes."""
from bisect import bisect_left, bisect_right
from collections import Counter
from hashlib import sha256
from math import isqrt
from typing import NamedTuple

import numpy as np


CENTER = 15_113_803
STEP = 30_030
SPAN = 13 * STEP
STOP = 536_838_146
ORIGIN = CENTER - SPAN // 2
FIRST = -((ORIGIN - 1) // SPAN)
END = (STOP - ORIGIN) // SPAN


def blocks():
    """Segmented odd sieve. Yield local lists and the global rank of their first prime."""
    small = bytearray(b"\1") * (isqrt(STOP - 1) + 1)
    divisors = []
    for p in range(3, len(small), 2):
        if small[p]:
            divisors.append(p)
            for multiple in range(p*p, len(small), 2*p):
                small[multiple] = 0

    seen = 1  # Count 2 separately.
    start = 0
    for first in range(FIRST, END, 16):
        last = min(first + 16, END)
        stop = STOP if last == END else ORIGIN + SPAN*last
        assert start % 2 == stop % 2 == 0
        mask = np.ones((stop - start) // 2, dtype=bool)
        if start == 0:
            mask[0] = False  # 1
        for p in divisors:
            if p*p >= stop:
                break
            # Solve start + 1 + 2*i = 0 mod p, suppress multiples from p² on.
            i = (-(start + 1) * ((p + 1) // 2)) % p
            mask[max(i, (p*p - start - 1) // 2)::p] = False
        primes = start + 1 + 2*np.flatnonzero(mask)
        edges = ORIGIN + SPAN*np.arange(first, last + 1)
        cuts = primes.searchsorted(edges).tolist()
        for k, j in enumerate(range(first, last)):
            lo, hi = cuts[k:k+2]
            yield j, primes[lo:hi].tolist(), seen + lo + 1
        seen += len(primes)
        start = stop
    assert seen == 28_191_098


def nearest(primes, target):
    above = bisect_left(primes, target)
    assert 0 < above < len(primes)
    if target - primes[above - 1] <= primes[above] - target:
        return above - 1
    return above


class Fit(NamedTuple):
    error: int
    start: int
    step: int
    unique: int


def fit(primes, positions, edge, first_rank, *, by_value, stop_edge=None):
    """Check every possible winning slope and its one or two best intercepts."""
    targets = [primes[i] for i in positions] if by_value else positions

    def extremes(a, b):
        if by_value:
            errors = [primes[a + i*b] - v for i, v in enumerate(targets)]
        else:
            errors = [a + i*b - v for i, v in enumerate(targets)]
        return min(errors), max(errors)

    # A trial chord bounds the error. Every admissible fit then lies
    # entirely inside this block, verified separately for each metric.
    chord = (positions[-1] - positions[0] + 6) // 12
    low, high = extremes(positions[0], chord)
    budget = max(-low, high)
    if by_value:
        assert edge <= targets[0] - budget or primes[0] == 2
        assert targets[-1] + budget < (edge+SPAN if stop_edge is None else stop_edge)
        left = [bisect_left(primes, v - budget) for v in (targets[0], targets[-1])]
        right = [bisect_right(primes, v + budget) - 1 for v in (targets[0], targets[-1])]
    else:
        left = [positions[0] - budget, positions[-1] - budget]
        right = [positions[0] + budget, positions[-1] + budget]
        assert left[0] >= 0 or primes[0] == 2
        left[0] = max(0, left[0])
        assert right[1] < len(primes)

    first_step = max(1, (left[1] - right[0] + 11) // 12)
    last_step = (right[1] - left[0]) // 12
    best = budget + 1
    winners = []
    for b in range(first_step, last_step + 1):
        start = max(left[0], left[1] - 12*b)
        stop = min(right[0], right[1] - 12*b)
        # Increasing a strictly raises both extremes. The best absolute
        # error is at the crossing of -min and max or its predecessor.
        lo, hi = start, stop + 1
        while lo < hi:
            mid = (lo + hi) // 2
            low, high = extremes(mid, b)
            if low + high < 0:
                lo = mid + 1
            else:
                hi = mid
        for a in (lo - 1, lo):
            if start <= a <= stop:
                low, high = extremes(a, b)
                error = max(-low, high)
                if error < best:
                    best = error
                    winners.clear()
                if error == best:
                    winners.append((first_rank + a, b))
    assert winners and best <= budget
    return Fit(best, *winners[0], int(len(winners) == 1))


def main():
    counts = Counter()
    digest = sha256()
    for j, primes, first_rank in blocks():
        edge = ORIGIN + SPAN*j
        targets = range(edge + STEP // 2, edge + SPAN, STEP)
        positions = [nearest(primes, v) for v in targets]
        assert all(abs(primes[i] - v) < STEP // 2 for i, v in zip(positions, targets, strict=True))
        rank = fit(primes, positions, edge, first_rank, by_value=False)
        value = fit(primes, positions, edge, first_rank, by_value=True)
        middle = primes[positions[6]]
        row = (j, middle, *rank, *value)
        digest.update((",".join(map(str, row)) + "\n").encode("ascii"))
        if j == 0:
            assert middle == CENTER
            assert rank == Fit(22, 966_695, 1815, 1)
            assert value == Fit(426, 966_701, 1814, 1)
        counts["blocks"] += 1
        counts["unique rank"] += rank.unique
        counts["unique value"] += value.unique
        within = rank.error <= 22 and value.error <= 426
        counts["within limits"] += within
        if rank.unique and value.unique:
            counts["both unique"] += 1
            if rank.start + 6*rank.step == value.start + 6*value.step == first_rank + positions[6]:
                counts["keep middle"] += 1
                counts["keep within limits"] += within
                adjacent = abs(rank.step - value.step) == 1
                counts["keep adjacent steps"] += adjacent
                counts["keep both conditions"] += within and adjacent
                print("Kept", j, middle, rank, value)
    assert counts["blocks"] == END - FIRST
    print("Inclusive j range", FIRST, END - 1, counts)
    print("Fits SHA-256", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
