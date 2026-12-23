"""Independent exhaustive check for straight 16-prime runs in one Prime Grid half."""
from math import gcd, isqrt, prod

import numpy as np

WIDTH = 32767
LAST = (WIDTH*WIDTH+1)//2
LENGTH = 16
SPAN = LENGTH-1
LIMIT = 251


def primes_through(limit):
    live = bytearray([1])*(limit+1)
    for p in range(2, limit+1):
        if live[p]:
            yield p
            if p*p <= limit:
                live[p*p::p] = bytes((limit-p*p)//p+1)


PRIMES = tuple(primes_through(isqrt(LAST)))
BASE = prod(p for p in PRIMES if p < LENGTH)


def prime(n):
    for p in PRIMES:
        if p*p > n:
            break
        if n % p == 0:
            return False
    return n >= 2


def wheel(step, *, length=LENGTH, limit=LIMIT):
    """Combine allowed residues by the Chinese remainder theorem."""
    modulus = 210
    starts = np.array([r for r in range(modulus) if gcd(r, modulus) == 1], np.int32)
    filters = []
    for p in PRIMES:
        if p > limit:
            break
        if p <= 7:
            continue
        good = np.ones(p, dtype=bool)
        good[(-np.arange(length)*step) % p] = False
        if p < length or step % p == 0 or modulus >= 2_000_000:
            filters.append(good)
            continue
        choices = np.flatnonzero(good).astype(np.int32)
        delta = (choices[:, None]-starts % p)*pow(modulus, -1, p) % p
        starts = (starts+modulus*delta).ravel()
        modulus *= p
    return modulus, starts, filters


def candidates(step, dx):
    """Return all possible starts, including small primes equal to a sieve modulus."""
    limit = LAST-SPAN*step
    left = max(0, SPAN*dx)
    right = min(WIDTH-1, WIDTH-1+SPAN*dx)
    for p in PRIMES:
        if p > min(limit, LIMIT):
            break
        if p >= LENGTH and left <= (LAST-p) % WIDTH <= right:
            yield p
    modulus, starts, filters = wheel(step)
    for offset in range(0, limit+1, modulus):
        values = starts+offset
        x = (LAST-values) % WIDTH
        values = values[(values > LIMIT) & (values <= limit) & (x >= left) & (x <= right)]
        for good in filters:
            if not len(values):
                break
            values = values[good[values % len(good)]]
        yield from map(int, values)


def main():
    # A start a < LENGTH makes the term at i=a composite. Thus every
    # prime p < LENGTH must divide the step to avoid a multiple in the run.
    assert BASE == 30030
    max_multiple = (LAST-17)//(SPAN*BASE)
    steps = 0
    tested = 0
    hits = []
    for d in range(1, max_multiple+1):
        step = d*BASE
        dy = (step+WIDTH//2)//WIDTH
        dx = step-WIDTH*dy
        if SPAN*abs(dx) >= WIDTH:
            continue
        steps += 1
        for a in candidates(step, dx):
            tested += 1
            if not all(prime(a+i*step) for i in range(LENGTH)):
                continue
            y, x = divmod(LAST-a, WIDTH)
            for i in range(LENGTH):
                u, v = x-i*dx, y-i*dy
                assert 0 <= u < WIDTH and 0 <= v <= WIDTH//2
                assert LAST-u-WIDTH*v == a+i*step
            hits.append((a, step, x, y, -dx, -dy))
    print("Step multiples, geometrically possible, trial-divided starts", max_multiple, steps, tested)
    print("Start, numerical step, x, y, pixel dx, dy", hits)
    assert hits == [(53297929, 9699690, 30364, 14756, -658, -296)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
