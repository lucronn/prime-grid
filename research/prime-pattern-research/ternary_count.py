"""Small exact counts, ternary transforms and pricing for ternary_count.md."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import ceil, gcd, log, log1p, prod

import numpy as np

from bank_prefix import supply
from binary_rank import timed
from binomial_bounds import RATE
from cubic_sign_price import PROOF
from cycle_bit import SQUARE_SECONDS
from inert_cube import POPULATION, inert_pool
from inert_shift_check import literal_counts
from primitive import divisors
from probe import YEAR
from quadratic_check import ramanujan
from signed_root import factors, run_controls
from structure import primes_through
from swan import remainder


def chi(n):
    assert n % 3
    return 1 if n % 3 == 1 else -1


def quotient(n):
    assert n % 3
    return (n*n-1)//3 % 3


@cache
def jordan(n):
    return prod(p**(2*e-2)*(p*p-1) for p, e in factors(n))


@cache
def cyclotomic(n):
    """Divide X^n-1 by the proper cyclotomic factors in F_3."""
    value = [2]+[0]*(n-1)+[1]
    for d in divisors(n)[:-1]:
        divisor = cyclotomic(d)
        result = [0]*(len(value)-len(divisor)+1)
        for offset in reversed(range(len(result))):
            scale = value[offset+len(divisor)-1]
            result[offset] = scale
            if scale:
                for j, v in enumerate(divisor):
                    value[offset+j] = (value[offset+j]-scale*v) % 3
        assert not any(value)
        value = result
    return value


def constant_at_order(values, d, constant):
    reduced = values.copy()
    reduced[0] = (reduced[0]-constant) % 3
    assert not remainder(reduced, cyclotomic(d))


def check_transforms():
    counts = Counter()
    for n in range(5, 258, 2):
        if n % 3 == 0:
            continue
        ds = divisors(n)
        sq = np.arange(n)**2 % n
        norms = np.bincount(((sq[:, None]+3*sq) % n).ravel(), minlength=n)
        coprime = np.gcd(np.arange(n), n)
        assert np.count_nonzero(np.gcd(coprime[:, None], coprime) == 1) == jordan(n)
        assert norms[1] == prod(p**(e-1)*(p-chi(p)) for p, e in factors(n))
        mobius_sum = sum(ramanujan(d, 1)*quotient(n//d) for d in ds)
        assert mobius_sum % 3 == jordan(n)//3 % 3
        axis = [quotient(n)]+[0]*(n-1)
        for p, exponent in factors(n):
            for j in range(1, exponent+1):
                size = p**j
                for r in range(0, n, n//size):
                    axis[r] -= quotient(p)*pow(size, -1, 3)
        coefficients = []
        for r, count in enumerate(norms.tolist()):
            assert count == sum(n//d*chi(d)*ramanujan(d, r) for d in ds)
            shifted = count-n*n*(r == 0)
            assert shifted % 3 == 0 and shifted//3 % 3 == axis[r] % 3
            coefficients.append(shifted//3 % 3)
        values = [quotient(int(g)) for g in coprime]
        for d in ds:
            scalar = sum(n//e*(jordan(e)//3) for e in ds if e > 1 and e % d == 0)
            constant_at_order(values, d, scalar)
            constant_at_order(coefficients, d, quotient(d))
            counts["orders"] += 1
        if n % 3 == 2:
            m = (n+1)//3
            for t in range(n):
                g = gcd(n, t)
                residues = [t*x % n for x in range(n)]
                a = sum(r % 3 == 1 for r in residues)
                assert 3*a == n+chi(g)*g and (a+values[t]) % 3 == quotient(n)
                assert 6*sum(r*(r-n) for r in residues) == n*(g*g-n*n)
                assert all((3*r % n % 3 == 1) == (m <= r < 2*m) for r in residues)
                counts["middle rows"] += 1
        counts["moduli"] += 1
        counts["fibers"] += n
        counts["pairs"] += n*n
    print("transform", dict(counts))


def affine(n, counts):
    counts["residues"] += n
    return sum(x**3 % n == x for x in range(n)) % 9 == 3


def middle(n, counts):
    target = quotient(n)
    for t in range(1, n):
        g = gcd(n, t)
        if (n+chi(g)*g)//3 % 3 != target:
            counts["rows"] += t
            return False
    counts["rows"] += n-1
    return True


def check_counts():
    totals = Counter()
    for n in (*range(5, 258, 2), 275, 325, 425, 575, 3125):
        if n % 9 not in (2, 5):
            continue
        parts = factors(n)
        projective = literal_counts(n)
        twists = [projective[j, n-1] for j in range(3)]
        roots = sum(x**3 % n == x for x in range(n))
        assert roots == 3**len(parts) and sum(twists) % 9 == roots % 9
        assert twists[1] >= roots
        squares = Counter(x*x % n for x in range(n))
        norm_one = sum(squares[(1-3*y*y) % n] for y in range(n))
        assert norm_one == prod(p**(e-1)*(p-chi(p)) for p, e in parts)
        assert (norm_one//3-jordan(n)//3) % 3 == 0
        assert (jordan(n) % 9 != 0) == (len(parts) == 1)
        assert middle(n, Counter()) == (parts == [(n, 1)])
        if len(parts) == 1:
            p, e = parts[0]
            assert quotient(n) == e*quotient(p) % 3
            assert jordan(n)//3 % 3 == quotient(p)
            totals["primes" if e == 1 else "proper powers"] += 1
        else:
            totals["mixed"] += 1
        if n >= 275:
            print("extra", n, twists, roots, norm_one % 9, jordan(n) % 9, quotient(n))
    print("counts", dict(totals))


def controls():
    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
    with timed(times, "extra"):
        trial = primes_through(997)
    run_controls(cases, "uniform", lambda n, counts: True, times["pool"])
    run_controls(cases, "TF997", lambda n, counts: all(n == p or n % p for p in trial),
                 times["pool"]+times["extra"])
    run_controls(cases, "affine", affine, times["pool"])
    run_controls(cases, "middle", middle, times["pool"])
    run_controls(cases, "factored", lambda n, counts: 3**len(factors(n)) % 9 == 3,
                 times["pool"])


def budget():
    lo, hi = 0, POPULATION
    while hi-lo > 1:
        mid = (lo+hi)//2
        if 2*supply(mid) >= 1:
            hi = mid
        else:
            lo = mid
    assert 2*supply(lo) < 1 <= 2*supply(hi)
    trials = ceil(log(0.5)/log1p(-float(RATE)))
    print("independent median, years", trials, float((trials+1)*PROOF/(YEAR*86400)))
    for h in (hi, POPULATION):
        print("positions, conditional lower", h, float(supply(h)))
        for ratio in (1, 2, 3):
            room = (YEAR-76)*86400-2*ratio*PROOF-Fraction(POPULATION, 1000)
            seconds = room/h
            print("relative cost, seconds, products", ratio, float(seconds),
                  int(seconds/(ratio*SQUARE_SECONDS)))


if __name__ == "__main__":
    check_transforms()
    check_counts()
    controls()
    budget()
