"""Exact bounds for two screens on the distinct power image."""

from fractions import Fraction as Q
from math import comb, factorial

from order import series
from overlap import RAW, SIEVE
from probe import DAYS, HI, LO, M, YEAR, check_constants
from structure import primes_through


LOG_FLOOR = 115_000_000
LOG_LOG = Q(1857, 100)
TAIL = Q(1, 2**25)
MASS = {2: Q(89, 10), 6: Q(1), 8: Q(251, 1000), 12: Q(16, 1000)}


def exp_lower(x):
    return sum(x**j/factorial(j) for j in range(65))


def prime_mass():
    check_constants()
    assert (M-30)*LO > LOG_FLOOR
    assert exp_lower(LOG_LOG) > M*HI+2
    # Odd primes one modulo four. Round every reciprocal down.
    small = [p for p in primes_through(65536) if p % 4 == 1]
    scale = 10**12
    removed = Q(sum(scale//p for p in small), scale)
    correction = Q(1, 2) + HI/LOG_FLOOR
    upper = LOG_LOG/2 + correction - removed
    assert upper < MASS[2]
    print("sum removed, count, square-case tail bound", float(removed), len(small), float(upper))
    for s in (6, 8, 12):
        # Partial summation of Brun–Titchmarsh above the common trial sieve.
        room = 2**(s-2)*MASS[s] - Q(1, LOG_FLOOR)
        assert exp_lower(room) > Q(M-s, SIEVE-s)
    assert Q(1, 2**SIEVE-1) < TAIL


def all_factors(s):
    """One small factor with the cofactor on a progression, avoiding low orders."""
    L = (M-s)*LO
    a = 2**s
    assert (Q(3, 2)+4/L+4*LOG_LOG)/a < Q(1, 100)
    assert Q(500, 99)+80/exp_lower(Q(4)) < Q(66, 10)
    # log 20 > 2.9, with the upper series checked independently of log().
    assert series(Q(29, 10)) < 20
    weighted = 3*L/(2*(L-1)) + 4*(L/(20*(L-20)) + 2*LOG_LOG-Q(29, 10))
    end = 20+80*L/(L-20)
    assert weighted < 140 and end < 101
    coefficient = Q(66, 10)*140+101
    exponent = a//2+1
    # Exponents above lambda can change the permutation sign.
    assert exponent > 8192 and M*(exponent-2) > 8195*exponent
    return RAW*(coefficient/(a*L)+Q(1, 2**8192))


def root_risk(s, field, j, margin, weighted_j):
    """Use the number of divisors made from j different allowed primes."""
    exponent = 2**(s-1)
    order = next(i for i in range(1, field) if pow(exponent, i, field) == 1)
    required = order+1
    fraction = 1 - 2*j/(required*(1-margin))
    assert fraction > 0 and j < required/2
    mass = MASS[s]
    u = margin*LOG_FLOOR
    assert u > 10**6 and 4*Q(10**6, 2**20000) < Q(41, 10)-Q(200, 49)
    cap = Q(41, 10)*series(mass+TAIL)/u
    risk = RAW*cap*mass**j/(factorial(j)*comb(required, j)*fraction)
    # Weight each chosen product by max(0, log(D/d)/log(D) - 0.0001).
    cutoff = Q(1, 10000)
    length = cutoff*LOG_FLOOR
    assert 4*length/exp_lower(length/500) < Q(401, 100)-Q(2000, 499)
    weight = 1-cutoff-Q(2*weighted_j, required)
    assert weight > 0
    cap = Q(401, 100)*series(mass+TAIL)/LOG_FLOOR
    improved = RAW*cap*mass**weighted_j/(factorial(weighted_j)*comb(required, weighted_j)*weight)
    print("s, field, order, subset sizes, ordinary and weighted risks",
          s, field, order, j, weighted_j, float(risk), float(improved))
    return risk, improved


def budget():
    low = RAW*62//1000-100_000
    high = RAW//16+100_000
    hit = 1 - 1/exp_lower(Q(178, 100)*SIEVE*low/(2*M))
    supply = Q(RAW, 16*100_000**2)+Q(1, 2**254)
    seconds = (YEAR-75-2*DAYS)*86400/high
    print("survivor count and seconds", low, high, float(seconds))
    for s, target in ((14, Q(6, 100)), (30, Q(1, 10**6))):
        risk = all_factors(s)
        assert risk < target
        print("s, all-factor risk", s, float(risk))
    for s, field, j, percent, weighted_j, target in (
            (2, 37, 16, 7, 17, Q(6, 100)), (2, 53, 25, 3, 26, Q(1, 10**6)),
            (6, 13, 5, 10, 6, Q(6, 100)), (6, 19, 8, 10, 9, Q(1, 10**6)),
            (8, 11, 5, 4, 5, Q(6, 100)), (8, 13, 6, 4, 6, Q(1, 10**6)),
            (12, 3, 1, 20, 1, None), (8, 5, 2, 10, 2, None)):
        risk, improved = root_risk(s, field, j, Q(percent, 100), weighted_j)
        assert improved < risk and (target is None or risk < target)
        success = hit-supply-improved
        assert success > Q(1, 2)
        print("conditional success", float(success))


if __name__ == "__main__":
    prime_mass()
    budget()
