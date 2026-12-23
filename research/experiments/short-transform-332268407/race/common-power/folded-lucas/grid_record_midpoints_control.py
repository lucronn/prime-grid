"""Control for the same Prime Grid overlaps with a provable small multiplier."""
from math import sqrt

from flint import ctx, fmpz
import numpy as np

from grid_record_midpoints import (
    BASE, D, DEPTH, LENGTH, cpu, pairs, row_indices, small_primes, strike,
)

H = 48_766_859_174
ALIGNED = [7, 17, 23, 31, 41, 47, 71, 151]


def samples(data):
    """Draw floor(matches/8) from each group on every row."""
    where = (data-BASE)//6
    rng = np.random.default_rng(8_195_788)
    paired, unpaired = [], []
    for i, j in row_indices():
        left, right = where.searchsorted((i, j))
        hits = where[left:right]
        size = len(hits)//8
        if not size:
            continue
        free = np.ones(j-i, bool)
        free[hits-i] = False
        paired.append(rng.choice(hits, size, replace=False))
        unpaired.append(i+rng.choice(np.flatnonzero(free), size, replace=False))
    return np.concatenate(paired), np.concatenate(unpaired)


def control():
    ctx.threads = 1
    started = cpu()
    factors = fmpz(2*(H*D)**2-1).factor()
    assert [int(p) for p, _ in factors if p <= DEPTH] == ALIGNED
    print("anchor factors", factors)
    samples_by_row = samples(pairs())
    flags = bytearray([1])*LENGTH
    arr = np.frombuffer(flags, np.uint8)
    assert all(2*H % q for q in ALIGNED)
    for q in ALIGNED:
        strike(flags, q, 2*H**2 % q)
    protected = [np.count_nonzero(arr[group]) for group in samples_by_row]
    assert protected[0] == len(samples_by_row[0])
    for q in small_primes(DEPTH):
        if q % 8 in (1, 7) and q not in ALIGNED and H % q:
            strike(flags, q, 2*H**2 % q)
    print("initial, through eight, through full cutoff, FLINT primes, raw and conditional rates")
    results = []
    for group, partial in zip(samples_by_row, protected, strict=True):
        survivors = group[arr[group] != 0]
        primes = 0
        for j in survivors:
            a = BASE + 6*int(j)
            n = fmpz(2*(H*a)**2-1)
            primes += n.is_prime()
        print(len(group), partial, len(survivors), primes,
              primes/len(group), primes/len(survivors))
        results.append((len(survivors), primes))
    (n1, p1), (n2, p2) = results
    assert (n1, p1, n2, p2) == (54_473, 15_267, 25_507, 7_140)
    ratio = p1*n2/(p2*n1)
    stderr = sqrt(1/p1-1/n1 + 1/p2-1/n2)
    print("conditional relative rate, simple binomial 95% interval",
          ratio, ratio*np.exp(-1.96*stderr), ratio*np.exp(1.96*stderr))
    print("CPU seconds", round(cpu()-started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    control()
