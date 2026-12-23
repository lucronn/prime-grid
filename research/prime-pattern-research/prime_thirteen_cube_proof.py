"""Certify the finite premise of the unbounded subset-sum obstruction."""
from math import gcd, isqrt

FIRST = 14_933_623
STEP = 30_030
LAST = FIRST + 12*STEP
LIMIT = 536_838_145
CUT = 719


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def is_line(start):
    return all(prime(start + j*STEP) for j in range(13))


def census():
    # Replay rows of each coprime column as bits from low to high. A prime
    # no larger than the sieve cut could be a multiple of itself, so handle
    # *all* starts through the cut separately, even non-coprime starts.
    hits = [a for a in range(1, CUT+1) if is_line(a)]
    height = (LIMIT-1)//STEP + 1
    full = (1 << height)-1
    sieves = []
    for p in range(2, CUT+1):
        if not prime(p) or STEP % p == 0:
            continue
        period = sum(1 << j for j in range(0, height, p))
        sieves.append((p, pow(STEP, -1, p), period))
    columns = candidates = 0
    for a in range(1, STEP+1):
        if gcd(a, STEP) != 1:
            continue
        columns += 1
        mask = full >> (height-1-(LIMIT-a)//STEP)
        if a <= CUT:
            mask ^= 1
        for p, inverse, period in sieves:
            first = -a*inverse % p
            mask &= ~(period << first)
        # Each set bit left after these intersections begins 13 surviving rows.
        runs = mask
        for j in range(1, 13):
            runs &= mask >> j
        candidates += runs.bit_count()
        while runs:
            j = (runs & -runs).bit_length()-1
            start = a+j*STEP
            assert CUT < start <= LIMIT-12*STEP
            if is_line(start):
                hits.append(start)
            runs &= runs-1
    assert columns == 5760 and hits == [FIRST]
    print("Columns, candidates above cut, starts", columns, candidates, hits)


def reduction():
    line = {FIRST+i*STEP for i in range(13)}
    bound = sum(line) - (len(line)-1)*2
    assert bound == 196_479_415 < LIMIT
    print("Upper bound from counting each used move at least once", bound)
    d = 1
    while 2**(d+1) <= (d+1)*LAST:
        d += 1
    # 2^d / d is strictly increasing after d = 1.
    assert d == 28 and d*LAST < LIMIT
    print("Dimensions, maximum upper bound, next dimension", d, d*LAST, 2**(d+1), (d+1)*LAST)
    total = FIRST+LAST
    assert {total-p for p in line} == line and [p for p in line if p == total-p] == [15_113_803]
    # If we allow collisions, four moves generate precisely the 13 values.
    points = [FIRST]
    for rise in (1, 2, 3, 6):
        points += [x + rise*STEP for x in points]
    assert len(points) == 16 and set(points) == line
    print("Repeated values without distinctness", sorted(p for p in line if points.count(p) > 1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    reduction()
    census()
