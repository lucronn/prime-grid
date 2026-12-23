"""Retest the leading grid shift on an adjacent, disjoint range of integers."""
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz

from grid_strip_holdout import (BLOCK, CUTOFF, FIRST, LAST, REMAINING, REPORTS,
                                SPAN, STOP, WIDTH, Score, archive_hits, previous, small_primes)

ROWS = 16_384
TOP = LAST + ROWS * WIDTH
GAP = 30_030
WINNER = 1062
STARTS = np.arange(LAST % 7 + 1, WIDTH - GAP - 6, 7)
LEFT = (STARTS[:, None] + np.arange(SPAN)).flatten()
PRIMES = tuple(small_primes(isqrt(TOP)))


def rows(high, count, cutoff):
    """Sieve a contiguous interval of odd integers, then unpack the grid."""
    length = count * WIDTH
    assert high - length >= PRIMES[-1]
    first = high - (1 - high % 2)
    odd = np.ones((length + high % 2)//2, dtype=bool)
    for p in PRIMES[1:]:
        if p > cutoff:
            break
        start = first * ((p + 1)//2) % p
        odd[start::p] = False
    full = np.zeros(length, dtype=bool)
    full[high - first::2] = odd
    return full.reshape(count, WIDTH)


def holdout():
    assert len(STARTS) == 390 and STARTS[-1] == 2728
    assert TOP - ROWS*WIDTH == LAST
    assert len(np.unique(np.r_[LEFT, LEFT + GAP])) == len(LEFT)*2
    winner = (LEFT >= WINNER) & (LEFT < WINNER + SPAN)
    scores = {s: (Score(), Score()) for s in ('all', 'winner')}
    per_band = np.zeros(len(STARTS), dtype=np.int64)
    for y in range(0, ROWS, BLOCK):
        high = TOP - y*WIDTH
        eligible = rows(high, BLOCK, CUTOFF)
        both = eligible[:, LEFT] & eligible[:, LEFT + GAP]
        full = rows(high, BLOCK, isqrt(high))
        a, b = full[:, LEFT], full[:, LEFT + GAP]
        hits = (a & b).sum(axis=0)
        per_band += hits.reshape(-1, SPAN).sum(axis=1)
        for mask, label in [(slice(None), 'all'), (winner, 'winner')]:
            raw, screened = scores[label]
            raw.add(np.full(len(hits[mask]), BLOCK), a[:, mask].sum(axis=0),
                    b[:, mask].sum(axis=0), hits[mask])
            allowed = both[:, mask]
            screened.add(allowed.sum(axis=0), (allowed & a[:, mask]).sum(axis=0),
                         (allowed & b[:, mask]).sum(axis=0), hits[mask])
    for label, pair in scores.items():
        pair[0].report(label + ' raw')
        pair[1].report(label + ' screened')
    for label, values in [('all', (2_309_104, 1_124_883, 1_123_454, 547_551, 547_361.227140)),
                          ('winner', (6469, 3177, 3070, 1544, 1503.792190))]:
        adjusted = scores[label][1]
        assert (adjusted.eligible, adjusted.picks, adjusted.positives, adjusted.hits,
                round(adjusted.expected, 6)) == values
    print('held-out best, count, bands above original winner',
          STARTS[per_band.argmax()], per_band.max(), np.count_nonzero(per_band > 1544))
    print('complete wheel ratio', prod(p/(p-1) if GAP % p == 0 else 1-1/(p-1)**2
                                      for p in PRIMES if p <= CUTOFF and WIDTH % p))


def exponents():
    # A prize candidate itself cannot lie in any pair of the requisite complete bands.
    columns = {(LAST + 1 - pow(2, r, WIDTH)) % WIDTH for r in range(15) if gcd(r, 15) == 1}
    assert pow(2, 15, WIDTH) == 1
    assert (LAST-1) % WIDTH == 16383
    assert not (columns | {16383}) & set(np.r_[LEFT, LEFT + GAP])
    print('Mersenne columns', sorted(columns))
    # On the visible chart, count both choices for which endpoint is the exponent.
    excluded = set(previous()) | set(archive_hits()) | set(REPORTS)
    endings = [[], []]
    start = (LAST-STOP)//WIDTH
    stop = (LAST-FIRST)//WIDTH + 1
    for row in range(start, stop, BLOCK):
        high = LAST-row*WIDTH
        grid = rows(high, min(BLOCK, stop-row), isqrt(high))
        y, j = np.nonzero(grid[:, LEFT] & grid[:, LEFT+GAP])
        a = high-y*WIDTH-LEFT[j]
        for output, endpoint in zip(endings, [a, a-GAP]):
            output.extend(map(int, endpoint[(endpoint >= FIRST) & (endpoint <= STOP)]))
    for label, items, offset in zip(('left', 'right'), endings, (0, GAP)):
        assert len(items) == len(set(items))
        clean = [p for p in items if p not in excluded and
                 all(pow(fmpz(2), p, 2*b*p+1) != 1 for b in range(1, 20))]
        winner = [p for p in clean if WINNER <= (LAST-p) % WIDTH - offset < WINNER+SPAN]
        # Even if all 55 sparse exclusions fall here, this many survive.
        for name, group in [('all', clean), ('winning band', winner)]:
            assert len(group) > 55
            print(label, name, 'before sparse exclusions, lower count, selection ceiling',
                  len(group), len(group)-55, REMAINING/(len(group)-55))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    started = process_time()
    holdout()
    exponents()
    print('CPU seconds', process_time()-started)
