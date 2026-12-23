"""Test the viewer's preferred shifts on disjoint upper-half prime pairs."""
from collections import defaultdict
from functools import cache
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_scan_winners import address
from grid_strip_holdout import LAST, Score, WIDTH, small_primes

CUTS = (1, 11, 251, 719)
BLOCK = 256


def lines():
    """Yield axis, line, step along the line, start position, and length."""
    for first in (9000, 25500):
        for x in range(first, first+384):
            yield "column", x, WIDTH, 0, WIDTH//2
    for first in (350, 1100, 1750, 2400):
        for y in range(first, first+320):
            yield "row", y, 1, 9800, 12288
    for x in range(13800, 14824):
        yield "down", x-3200+WIDTH-1, WIDTH+1, 3200, 8192
    for x in range(21000, 23048):
        yield "up", x+11392, WIDTH-1, 11392, 4096


def check_disjoint():
    # In the upper half every grid address is unique. Check endpoints and
    # guards for the 2,310-column and 330-row translations in every row.
    for y in range(WIDTH//2):
        intervals = [(x-d, x-d+384) for x in (9000, 25500) for d in (0, 2310)]
        for first in (350, 1100, 1750, 2400):
            for d in (0, 330):
                if first-d <= y < first-d+320:
                    intervals.append((9800, 9800+12288))
        if 3200 <= y < 11392:
            x = 13800 + y-3200
            intervals.extend((x-d, x-d+1024) for d in (0, 2310))
        if 11392 <= y < 15488:
            x = 21000 - (y-11392)
            intervals.extend((x-d, x-d+2048) for d in (0, 2310))
        intervals.sort()
        assert intervals[0][0] >= 0 and intervals[-1][1] <= WIDTH
        assert all(a[1] <= b[0] for a, b in zip(intervals, intervals[1:]))


@cache
def strikes(step, ceiling=LAST):
    return [(p, pow(step, -1, p) if step % p else None)
            for p in small_primes(isqrt(ceiling))]


def screen(start, step, size, *, ceiling=LAST):
    assert isqrt(ceiling) < start-(size-1)*step <= start <= ceiling
    keep = np.ones(size, dtype=bool)
    masks = {1: keep.copy()}
    for p, inverse in strikes(step, ceiling):
        if inverse is None:
            if start % p == 0:
                keep.fill(False)
        else:
            keep[start*inverse % p::p] = False
        if p in CUTS:
            masks[p] = keep.copy()
    return masks, keep


def main():
    check_disjoint()
    scores = defaultdict(Score)
    digest = sha256()
    samples = 0
    for axis, line, step, pos, size in lines():
        dest = line - (330 if axis == "row" else 2310)
        source = address(axis, line, pos)
        target = address(axis, dest, pos)
        assert target-source == (330*WIDTH if axis == "row" else 2310)
        left, prime = screen(source, step, size)
        right, label = screen(target, step, size)
        for i in range(0, size, 127):
            for n, anchor, flag in ((source, line, prime), (target, dest, label)):
                assert n-step*i == address(axis, anchor, pos+i)
                assert flag[i] == bool(fmpz(n-step*i).is_prime())
                samples += 1
        starts = np.arange(0, size, BLOCK)

        def counts(flags):
            return np.add.reduceat(flags, starts, dtype=np.int64)

        hits = counts(prime & label)
        for cut in CUTS:
            eligible = left[cut] & right[cut]
            picks = eligible & prime
            digest.update(eligible)
            digest.update(picks)
            outcome = counts(eligible), counts(picks), counts(eligible & label), hits
            scores[axis, cut].add(*outcome)
            scores["total", cut].add(*outcome)

    for (axis, cut), score in sorted(scores.items()):
        score.report(f"{axis} through {cut}")
        print("percent, expected percent", 100*score.hits/score.picks,
              100*score.expected/score.picks)
    assert (scores["column", 1].eligible, scores["column", 719].picks,
            scores["column", 719].hits) == (12582144, 265857, 164270)
    assert round(scores["column", 719].expected, 2) == 164196.51
    print("Checked addresses, mask digest", samples, digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    main()
    print("CPU seconds", process_time()-started)
