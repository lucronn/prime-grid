"""Can the hidden-line clues predict prime yield on subsequent placements?"""
from fractions import Fraction as F
from math import prod
from time import process_time

import numpy as np
from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_cover import AXES, LINE, MODULI, PERIOD, PIVOT, QS, SMALL, marked, minimum, residues


def exact(sites, limit):
    """Conditional on passing the side screen through 31, using coprime CRT factors."""
    primes = [q for q in QS if 31 < q <= limit]
    assert all(PERIOD % q for q in primes)
    def fraction(offsets):
        return prod(F(len(residues(offsets, q)), q) for q in primes)
    clue = fraction(sites)
    direct = fraction(LINE)
    joint = fraction(sites | LINE)
    eligible = sum(fraction({z}) for z in LINE)
    predicted = sum(fraction(sites | {z}) for z in LINE)/clue
    print("Limit, clue, direct, both, direct given clue, clue given direct", limit,
          *(f"{float(x):.12g}" for x in (clue, direct, joint, joint/clue, joint/direct)))
    print("Expected surviving slots, all and inferred", float(eligible), float(predicted))
    return clue, direct, joint


def sieve(points, offsets, primes):
    keep = np.ones(len(points), dtype=bool)
    for q in primes:
        allowed = np.ones(q, dtype=bool)
        for offset in offsets:
            allowed[-offset % q] = False
        keep &= allowed[points % q]
    return keep


def test():
    distant, nearby = marked()
    hidden = minimum(set(), (distant | nearby | AXES)-LINE, MODULI, 34)
    sites, = (s for s in hidden if len(s & AXES) == 10)
    assert all(residues(sites, q) <= residues(LINE, q) for q in SMALL)
    probability = exact(sites, 43)
    exact(sites, 719)
    indices = np.arange(4, 100_004, dtype=np.int64)
    assert PIVOT+100_003*PERIOD+max(sites) < 2**63
    points = PIVOT+indices*PERIOD
    pool = sieve(points, sites, SMALL)
    assert np.all(sieve(points[pool], LINE, SMALL))
    # Independently evaluate the j screen over its complete short period.
    step = 7*11*13
    allowed = [all((PIVOT+j*PERIOD) % q in residues(sites, q) for q in (7, 11, 13))
               for j in range(step)]
    assert np.array_equal(pool, np.array(allowed)[indices % step])
    selected = points[pool]
    primes = (37, 41, 43)
    start = process_time()
    clue = sieve(selected, sites, primes)
    middle = process_time()
    direct = sieve(selected, LINE, primes)
    stop = process_time()
    print("Host CPU ms, 34 vs 13", (middle-start)*1000, (stop-middle)*1000)
    for offsets, passed in ((sites, clue), (LINE, direct)):
        # Mark a whole j progression per forbidden residue, reversing the loop order.
        keep = np.ones(len(indices), dtype=bool)
        for z in sorted(offsets):
            for q in primes:
                first = (-(PIVOT+z)*pow(PERIOD, -1, q)-4) % q
                keep[first::q] = False
        assert np.array_equal(passed, keep[pool])
    print("Finite sample minus CRT fractions",
          *(float(F(int(v.sum()), len(selected))-p)
            for v, p in zip((clue, direct, clue & direct), probability, strict=True)))

    values = selected[:, None]+np.array(sorted(LINE))[None, :]
    assert len(np.unique(values)) == values.size
    start = process_time()
    actual = np.array([bool(fmpz(int(x)).is_prime()) for x in values.flat]).reshape(values.shape)
    middle = process_time()
    check = np.array([bool(is_prime(int(x))) for x in values.ravel()[::-1]])
    assert np.array_equal(actual.ravel(), check[::-1])
    print("CPU ms, FLINT and GMP", (middle-start)*1000, (process_time()-middle)*1000)
    counts = actual.sum(axis=1)
    assert not np.any((counts == 13) & ~direct)
    for title, mask in (("All", np.ones_like(clue)), ("Clue", clue), ("Direct", direct),
                        ("Both", clue & direct), ("Direct only", direct & ~clue)):
        subset = counts[mask]
        print(title, len(subset), "prime count, mean, best, full",
              subset.sum(), subset.mean(), subset.max(), (subset == 13).sum())
    print("Mean difference within direct survivors by 10,000-index block")
    for k in range(10):
        sample = ((indices[pool]-4)//10_000 == k) & direct
        print(k+1, (sample & clue).sum(),
              round(counts[sample & clue].mean()-counts[sample & ~clue].mean(), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    test()
