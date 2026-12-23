"""Test the universal prime-spacing pattern around the full-size grid labels."""
from math import isqrt
from time import process_time

import numpy as np
from flint import fmpz

from grid_proth_rising import GAP, remaining_mask
from grid_strip_holdout import small_primes
from mersenne_grid_selection import WIDTH
from proth_binary_interval import COUNT, LIMIT, POWER, offset
from proth_cm58wraplogarchive import prime_index
from proth_interval_nodes import interval


def offsets():
    """Directly sieve all displacements with -LIMIT <= 1+delta <= LIMIT."""
    flags = np.ones(2*LIMIT+1, dtype=bool)
    flags[LIMIT % 2::2] = False
    primes = prime_index(0, LIMIT+1, list(small_primes(isqrt(LIMIT)))[1:])
    assert len(primes) == 3_019_814
    for prime in primes:
        p = int(prime)
        start = (LIMIT-1) % 3 if p == 3 else LIMIT % p
        flags[start::p] = False
    hits = (np.flatnonzero(flags)-LIMIT-1).tolist()
    predicted = [0]
    power = 3
    while power <= LIMIT:
        predicted.extend([-power-1, power-1])
        power *= 3
    assert hits == sorted(predicted) and len(hits) == 33
    return hits


def allowed(delta):
    v = delta+1
    if not v or (v+1) % 3 == 0:
        return False
    while v % 3 == 0:
        v //= 3
    # Over these four lines and both shifts, |v| < LIMIT**2.
    assert abs(v) < LIMIT**2
    return abs(v) == 1 or (abs(v) > LIMIT and bool(fmpz(abs(v)).is_prime()))


def crosshairs():
    for stride in (1, WIDTH, WIDTH-1, WIDTH+1, GAP, 30_030):
        steps = [i for i in range(-(WIDTH//2), WIDTH//2+1) if allowed(stride*i)]
        nearest = sorted(steps, key=abs)[:7]
        if stride == GAP:
            assert steps == [0]
        print("Stride, total, nearest steps", stride, len(steps), nearest)


def full_checks():
    mask = remaining_mask()
    assert mask.size == COUNT and mask.sum() == 7_152_386
    h, y = interval()
    assert h % 3 == 1 and y % 3 == 2
    for j in (0, 1, 831_482, 5_291_308, COUNT-1):
        a = offset(j)
        assert h % (a*a) == 0
        n = 1+y//a
        assert n % GAP == 1541 and n % (WIDTH-1) == 21845
        assert n % WIDTH == n % (WIDTH+1) == 1
        assert ((n-1)//WIDTH) % GAP == 1540
        assert not (n-1) % (1 << POWER)
    print("Full-size labels checked", 5)


if __name__ == "__main__":
    start = process_time()
    print("Window size, offsets", 2*LIMIT+1, offsets())
    crosshairs()
    full_checks()
    print("CPU s", process_time()-start)
