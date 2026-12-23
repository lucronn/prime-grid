"""Replay parity obstructions to replacing the unit count by cancellations."""
from collections import Counter
from fractions import Fraction
from math import gcd, prod
from random import Random

from flint import fmpz

from proth_divisor_order import M, family, products

GRID = 2**64 + 13


def strata():
    """Each fixed gcd class has its own invariant, including nonunits."""
    odd_strata = 0
    prime_powers = 0
    for n in range(17, 24_000, 24):
        factors = fmpz(n).factor()
        parity = set()
        for x in range(1, n//3 + 1):
            d = n//gcd(x, n)
            parity.symmetric_difference_update((d,))
        expected = {int(p)**e for p, a in factors if p % 3 == 2
                    for e in range(1, a+1)}
        assert parity == expected
        odd_strata += len(parity)
        prime_powers += len(factors) == 1
        assert (n in parity) == (len(factors) == 1)
        if len(factors) > 1:
            assert parity and max(parity) < n
    print("Gcd partitions, prime powers, odd classes:", 1000, prime_powers, odd_strata)


def deleted(x, start, width):
    return x >> (start + width), x % (1 << start)


def grid_check(n, start, width, ell, t, slopes):
    """Use actual residues, then compare with the formula using only c."""
    k = t << start
    xs = [j*k*pow(ell, -1, n) % n for j in range(1, ell)]
    assert len(set(xs)) == ell-1
    assert sum(3*x < n for x in xs) == ell//3 and ell % 6 == 5
    reference = Counter(deleted(x, start, width) for x in xs)
    for a in slopes:
        labels = [a*x % n for x in xs]
        assert Counter(deleted(y, start, width) for y in labels) == reference
        for j, y in enumerate(labels, 1):
            c, remainder = divmod(ell*y - a*j*k, n)
            assert not remainder and 1 <= c < ell
            high = (c*(n-1) >> (start+width))//ell
            low = c*pow(ell, -1, 1 << start) % (1 << start)
            assert deleted(y, start, width) == (high, low)
    return xs


def small_grids():
    grids = labels = 0
    for m in range(5, 16):
        for h in range(1, min(1 << m, 150), 2):
            n = 1 + (h << m)
            if n*h % 5 == 0:
                continue
            for start in {0, (m-5)//2, m-5}:
                xs = grid_check(n, start, 5, 5, 1, (-3, -2, -1, 1, 2, 3))
                grids += 1
                labels += 6*len(xs)
    for ell in (5, 11, 17, 23, 29):
        width = 4*ell.bit_length()+5
        m = 2*width
        n = 1 + (7 << m)
        if n % ell == 0:
            continue
        for start in (0, width//2, width):
            visited = set()
            for t in range(ell+1, ell*2):
                if not fmpz(t).is_prime():
                    continue
                slopes = range(1-ell, ell)
                nonzero = [a for a in slopes if a]
                xs = grid_check(n, start, width, ell, t, nonzero)
                assert visited.isdisjoint(xs)
                visited.update(xs)
                grids += 1
                labels += len(nonzero)*len(xs)
    print("Disjointness and projection checks, grids and labels:", grids, labels)


def prize_grids():
    factors = family()
    assert prod(factors).bit_length() == 3225
    for ell in (5, GRID):
        assert ell % 6 == 5 and fmpz(ell).is_prime()
        assert all(p % ell for p in factors)
        target = -pow(2, -M, ell) % ell
        left = {x % ell for x in products(factors[:13])}
        right = {target*pow(x, -1, ell) % ell for x in products(factors[13:])}
        assert left.isdisjoint(right)
        print("Grid, forbidden multiplier, subset table sizes:", ell, target,
              len(left), len(right))
    bound = 1 << 125
    assert GRID-1 == (1 << 64) + 12
    assert (GRID-1)*(1 + (1 << 64)*bound) < 1 << 256
    assert 3*(GRID-1)*bound < 1 << 256
    assert bound - 126 > 125*(GRID + (1 << 117))


def short_difference(p, slopes, scale):
    """Find k by putting two multiples of the vector in the same box."""
    boxes = {}
    for x in range(p):
        key = tuple((x*a % p)*scale//p for a in slopes)
        if key in boxes:
            k = x-boxes[key]
            residues = [k*a % p for a in slopes]
            lifted = [min(w, w-p, key=abs) for w in residues]
            assert all(0 < scale*abs(w) < p for w in lifted)
            return k, lifted
        boxes[key] = x
    raise ValueError("No collision for this scale")


def interval_checks():
    """Cut arbitrary arcs at rational endpoints and compare both full grids."""
    rng = Random(20261216)
    scale = 2048
    p = 2**47 - 1
    while not fmpz(p).is_prime():
        p -= 2
    slopes = (1, rng.randrange(2, p), rng.randrange(2, p))
    assert scale**len(slopes) < p
    k, lifts = short_difference(p, slopes, scale)
    arcs = []
    for _ in range(120):
        lo, hi = sorted(rng.sample(range(10001), 2))
        arcs.append((Fraction(lo, 10001), Fraction(hi, 10001)))
    checked = skipped = 0
    for ell in (5, 11, 17, 23, 29):
        assert 2*ell**2 < scale
        if any(w % ell == 0 for w in lifts):
            continue
        xs = [j*k*pow(ell, -1, p) % p for j in range(1, ell)]
        assert sum(3*x < p for x in xs) % 2 == 1
        for lo, hi in arcs:
            if any(abs(edge - Fraction(j, ell)) <= Fraction(1, scale)
                   for edge in (lo, hi) for j in range(1, ell)):
                skipped += 1
                continue
            counts = [sum(lo <= Fraction(a*x % p, p) < hi for x in xs)
                      for a in slopes]
            assert counts == [sum(lo <= Fraction(j, ell) < hi
                                  for j in range(1, ell))]*len(slopes)
            checked += 1
    assert checked and skipped
    print("Whole interval counts, compared and near an endpoint:", checked, skipped)


def interval_budget():
    # Y = 2^128. Bound ln(2) between 2/3 and 7/10 in the prime estimate.
    assert 20*Fraction(2, 3) - 5 - Fraction(11, 2) - 1 > 1
    assert 128*Fraction(7, 10) < 128
    assert (1 << 88)//128 == 1 << 81
    assert (1 << 78) + (1 << 48)*(M+3225) < 1 << 80
    assert 2*(1 << 128)**2*(1 << 32) < 1 << 290
    exponent = M - 290*1_000_000 - 2 - 128
    assert exponent > 42_192_680
    print("Lower bound on log2 of interval errors:", exponent)


if __name__ == "__main__":
    strata()
    small_grids()
    prize_grids()
    interval_checks()
    interval_budget()
