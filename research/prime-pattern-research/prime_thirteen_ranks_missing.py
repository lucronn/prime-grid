"""Stress-test both fits after omitting any one intervening prime from the table."""
from collections import Counter

import numpy as np
from flint import fmpz

from prime_thirteen_ranks import GAP, START, fit, slopes

ROWS = np.arange(13, dtype=np.int32)


def local():
    original = START+GAP*ROWS
    primes = np.array([n for n in range(START-1200, int(original[-1])+1201, 2)
                       if fmpz(n).is_prime()], dtype=np.int32)
    pos = primes.searchsorted(original).astype(np.int32)
    assert np.array_equal(primes[pos], original) and pos[-1]-pos[0] == 21791
    return original, primes, pos


def candidates(original, primes, pos):
    """All possible winners under either bound. The deletion is between the endpoints."""
    def offsets(i):
        # Endpoint targets stay present. Allow a one-index shift for the deleted entry.
        local = np.flatnonzero((abs(primes-original[i]) <= 600)
                               | (abs(np.arange(len(primes))-pos[i]) <= 23))
        return local.astype(np.int32)-int(i == 12)

    first = offsets(0)
    last = offsets(12)
    left, right = np.nonzero((last[None, :]-first[:, None]) % 12 == 0)
    steps = (last[right]-first[left])//12
    assert min(steps) > 0
    return first[left, None]+steps[:, None]*ROWS


def check_three(primes, original, removed, radius, winner):
    """Only needed when the rank fit is unique. Use one-based global ranks."""
    base = 966_704-int(primes.searchsorted(START))
    for width in (radius-1, radius):
        lower = primes.searchsorted(original-width)
        upper = primes.searchsorted(original+width, side="right")-1
        low = lower+base-(removed < lower)
        high = upper+base-(removed <= upper)
        lower_step = (low[12]-high[9]+2)//3
        upper_step = high[9]-low[8]
        if width == radius:
            assert lower_step == upper_step == 1814
            assert low[8] == winner[8]+base and high[9] == winner[9]+base
        else:
            assert lower_step > upper_step


def main():
    original, primes, pos = local()
    lines = candidates(original, primes, pos)
    base = 966_704-int(pos[0])
    changes = Counter()
    eligible = 0
    for i in range(12):
        new_rank = pos+base-(ROWS > i)
        radius, ranks, unique = fit(original, tuple(map(int, new_rank)))
        rank_errors = abs(lines+base-new_rank).max(axis=1)
        rank_opts = lines[rank_errors == rank_errors.min()]
        assert rank_errors.min() == radius <= 23
        assert (len(rank_opts) == 1) == unique == (i < 8)
        if unique:
            assert tuple(rank_opts[0]+base) == ranks
            lo, hi = slopes(list(new_rank-radius), list(new_rank+radius))
            assert lo[0] == hi[0] == 1815
        print("Gap after row, rank error, optima", i+1, radius, len(rank_opts))
        # A line's replacement primes change only when the deleted position
        # crosses an index used by it. Partition the entire gap at these indices.
        start, stop = pos[i]+1, pos[i+1]
        cuts = np.unique(lines[(lines >= start) & (lines < stop)]+1)
        edges = np.unique(np.r_[start, cuts, stop])
        for removed, end in zip(edges[:-1], edges[1:], strict=True):
            restored = lines+(lines >= removed)
            assert np.array_equal(restored, lines+(lines >= end-1))
            values = primes[restored]
            errors = abs(values-original).max(axis=1)
            best = errors.min()
            assert best <= 600
            selected = np.flatnonzero(errors == best)
            count = int(end-removed)
            eligible += count
            if not unique:
                changes["rank tie"] += count
                continue
            only, = selected
            check_three(primes, original, removed, best, lines[only])
            center = int(values[only, 6])
            assert center == int(primes[rank_opts[0, 6]+int(rank_opts[0, 6] >= removed)])
            assert center == original[6]-(2 if i >= 6 else 0)
            assert best == (434 if removed >= pos[8]-24 else 426)
            changes[center, int(best)] += count
    assert eligible == 21_779
    print("Candidate lines, deletions, outcomes", len(lines), eligible, changes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
