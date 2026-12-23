"""Every short joint period, and a bound on the number of hits for any remaining prime."""
from collections import Counter
from hashlib import sha256
from math import prod
from time import process_time

import numpy as np
from flint import fmpz

from grid_parallel_sqprimitive import LAST, LIMIT, LOWER, RISE, ROWS, WIDTH
from grid_parallel_sqsplits import hits, strips, v_at


BOUND = 16_384
TRIAL = 32_000_000
COMBINED_DIGEST = "c56330f1024ceea6021068ec54cbbefc653ff5b4bc3dd6dda74d3c45d4216a28"
# The area bound for noncollinear members of an affine sublattice in the grid strip.
MAX_HITS = 2*(LAST-1)//(BOUND+1)+2


def short_primes():
    """A multiple of any period <= BOUND occurs in the upper half of the interval."""
    start = process_time()
    lo = BOUND//2+1
    four, nine = fmpz(4)**lo, fmpz(9)**lo
    found = set()
    largest = 0
    for h in range(lo,BOUND+1):
        factor = (four**4 - 1).gcd(nine + four if h % 2 else nine - four)
        largest = max(largest, factor.bit_length())
        if factor > LIMIT:
            factors = factor.factor()
            assert prod(p**e for p,e in factors) == factor
            for p,_ in factors:
                assert p.is_prime()
                if p > LIMIT and p % 12 == 1:
                    q = int(p)
                    assert pow(2,8*h,q) == 1 and pow(9,h,q) == pow(-4,h,q)
                    found.add(q)
        four *= 4
        nine *= 9
    print("Short period primes above 1M and 32M, maximum gcd bits, CPU seconds",
          len(found), sum(p > TRIAL for p in found), largest, round(process_time()-start, 4))
    return sorted(found)


def repeat_hits(p, grid):
    """Check powers along the original strips, stopping when the ratio repeats."""
    step = pow(3,4*ROWS,p)*pow(2,-4*ROWS-8*RISE,p)%p
    first = {}
    cur = 1
    for x in range(WIDTH):
        if cur == 1 and x:
            period = x
            break
        first[cur] = x
        cur = cur*step % p
    else:
        period = WIDTH
    for y,a,b,lo,hi in grid:
        target = (-pow(4,-a,p)*pow(9,-b,p)) % p
        if target not in first:
            continue
        index = first[target]
        if index < lo:
            index += (lo-index+period-1)//period*period
        for x in range(index,hi,period):
            r = y+x*ROWS
            assert (1+36*pow(3,4*r,p)*pow(2,4*v_at(r),p))%p == 0
            yield r


def line_maximum(mask):
    # Any line with MAX_HITS+1 points must have small horizontal and vertical drift.
    directions = []
    scale = 1 << 64
    for step in range(1,(LAST-1)//MAX_HITS+1):
        offset = (LOWER*step + scale//2)//scale
        if (abs(LOWER*step-offset*scale)-step)*MAX_HITS < scale:
            directions.append((step,offset))
    assert directions == [(1330,389),(2660,778)]
    counts = np.zeros(4629,dtype=np.int64)
    for y in range(1,ROWS+1):
        size = (LAST-y)//ROWS+1
        split = min(size, ((LOWER*y) % scale)//((RISE << 64)-ROWS*LOWER)+1)
        indices = np.flatnonzero(mask[y-1,:size] == 0)
        xi = 1330*((LOWER*y)>>64)-389*y + indices - 1330*(indices>=split)
        assert np.all((-1329 <= xi) & (xi <= 3299))
        np.add.at(counts,xi+1329,1)
    assert counts.max() < MAX_HITS
    print("Collinear bound and line, noncollinear bound", counts.max(),
          counts.argmax()-1329,MAX_HITS)
    return int(counts.sum())


def exclude(mask, r):
    y, x = (r-1)%ROWS, (r-1)//ROWS
    if mask[y,x]:
        return 0
    mask[y,x] |= 4
    return 1


def combine(mask_file, primes):
    # Copy on write preserves the dense trial mask for comparison.
    mask = np.memmap(mask_file, mode='c', dtype=np.uint8, shape=(ROWS,WIDTH))
    count = line_maximum(mask)
    assert count == 7_150_564
    grid = tuple(strips())
    repeated = 0
    for p in primes:
        if p <= TRIAL:
            for r in repeat_hits(p,grid):
                assert mask[(r-1)%ROWS,(r-1)//ROWS] & 2
                repeated += 1
    print("Short-period incidences rechecked inside the dense screen", repeated)
    supplied = Counter()
    for r,p in hits():
        if p <= TRIAL:
            assert mask[(r-1)%ROWS,(r-1)//ROWS] & 2
        else:
            supplied[p] += exclude(mask,r)
    print("New exclusions from signed sources", sum(supplied.values()), supplied.most_common(4))
    count -= sum(supplied.values())
    for p in primes:
        if p <= TRIAL:
            continue
        addresses = list(repeat_hits(p,grid))
        fresh = sum(exclude(mask,r) for r in addresses)
        count -= fresh
        print("Short period p, all incidences, new exclusions",p,len(addresses),fresh)
    assert count == LAST-np.count_nonzero(mask) == 7_146_230
    digest = sha256(mask).hexdigest()
    assert digest == COMBINED_DIGEST
    print("Combined remaining, mask digest",count,digest)
    return mask
