"""Rational bounds for orbit signs, including the recorded small-kernel audit."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt, log2, prod

from binomial_bounds import UPPER
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import YEAR
from structure import primes_through


FIELD = 2**31-1
THRESHOLD = 3*2**31
EXCEPTIONS = 2**22
LENGTH = 4096
# Two independent secrets.randbelow(FIELD) calls per row, fixed before evaluation.
DRAWS = (
    (402952107, 1549092901),
    (1543722286, 487775884),
    (448890675, 754699104),
    (1066455912, 1054113484),
    (458548155, 139099371),
    (478385663, 1923439682),
    (1085394621, 119592485),
    (2142577031, 1048796672),
    (852360413, 138225554),
    (2118843225, 1898053992),
    (942056892, 1070154243),
    (315797872, 866317232),
    (1909264995, 458086968),
    (302059074, 984918787),
    (2070282164, 1112455233),
    (896288011, 535851876),
)


def audit():
    assert all(FIELD % p for p in primes_through(isqrt(FIELD)))
    start = (2**31-7)//24+1
    size = (THRESHOLD-7)//24+1-start
    assert 2**31 < 24*start+7 <= 2**31+24
    assert THRESHOLD < 24*(start+size)+7 <= THRESHOLD+24
    mean = Q(LENGTH*EXCEPTIONS*(FIELD//size), FIELD)
    error = (1/(1+mean))**len(DRAWS)
    assert error < Q(1, 2**96)
    tests = [(q, pow(2, N_BITS, q)) for q in primes_through(257) if q >= 5]
    eligible = hits = 0
    for a, b in DRAWS:
        assert 0 <= a < FIELD and 0 <= b < FIELD
        for j in range(LENGTH):
            i = ((a*j+b) % FIELD)*size//FIELD
            p = 24*(start+i)+7
            k = pow(2, -N_BITS, p)
            if k > BOUND or k % 3 != 1:
                continue
            eligible += 1
            # Product must be a nonzero square at every auxiliary prime.
            if all(pow(p*(k*h-1), (q-1)//2, q) == 1 for q, h in tests):
                hits += 1
    print("audit slots, draws, eligible, unresolved, mean floor, log2 miss",
          size, LENGTH*len(DRAWS), eligible, hits, float(mean), log2(float(error)))
    assert hits == 0


def orbit_rows(m):
    """B^j/6^floor(j/2) = [[a,b],[3b,a]]."""
    a, b = 1, 0
    for j in range(m):
        assert a*a-3*b*b == 6**(j % 2)
        yield a, b
        a, b = 3*(a+b), a+3*b
        if j % 2:
            assert a % 6 == b % 6 == 0
            a, b = a//6, b//6


def sqrt_ceiling(n):
    return isqrt(n-1)+1


def local(m, i, lower):
    return Q((2*i-2)*sqrt_ceiling(lower)+2*(m-i), lower+1-2*m)


def moments(m, floor, include_multiple=True):
    chi, point = 0, 0
    for i in range(2, m+1, 2):
        error = local(m, i, floor)
        if include_multiple:
            error = max(error, local(m, i, BOUND)**2)
        chi += comb(m, i)*error**2
        point += comb(m, i)*error
    return chi, point


def exp_upper(x):
    assert 0 <= x < 2
    return sum(x**i/factorial(i) for i in range(16))+x**16/factorial(16)/(1-x/17)


def reciprocal_mass():
    # Apply the J(x) bound from probe.md on [2^28, 2^50].
    assert sum(Q(58, 100)**i/factorial(i) for i in range(7)) > Q(50, 28)
    mass = Q(58, 100)+Q(141, 100)/(28*Q(69314, 100000))
    mass += Q((N_BITS+28)*SUPPLY, 50*2**50)
    assert mass < Q(7, 10)
    print("prime reciprocal mass ceiling", float(mass))
    return Q(7, 10)


def retention(m, repeats, population, mass):
    loss = Q((2*m-1)*repeats, population)*mass/(1-Q(2*m-1, BOUND))
    return 1/exp_upper(loss)


def check_swap():
    """All binary two-point comparison laws on a quarter grid, three slots, one test."""
    checks = 0
    for first, second in product(range(5), repeat=2):
        probs = (Q(1, 2), Q(first, 4), Q(second, 4))
        chi = max((2*x-1)**2 for x in probs[1:])
        # For each of four histograms choose one symbol to prefer, ties randomized.
        for policy in product(range(2), repeat=4):
            alpha = 0
            left = [0, 0]
            right = [0, 0]
            for bits in product(range(2), repeat=3):
                chance = prod(p if y else 1-p for p, y in zip(probs, bits))
                preferred = policy[sum(bits)]
                if preferred not in bits:
                    preferred ^= 1
                shares = [Q(int(y == preferred), bits.count(preferred)) for y in bits]
                alpha += chance*shares[0]
                for j in (1, 2):
                    ratio = 2*(probs[j] if bits[0] else 1-probs[j])
                    left[j-1] += chance*shares[0]*ratio
                    right[j-1] += chance*shares[j]*ratio
            assert left == right
            weighted = sum(left)/2
            assert (alpha-weighted)**2 <= alpha*(1-alpha)*chi
            assert weighted**2 <= (1+chi)/2
            checks += 1
    print("synthetic swap controls", checks)


def prices():
    full = (N_BITS-2+6*BOUND.bit_length()+4)*SQUARE_SECONDS
    short = (83_065_262-2)*SQUARE_SECONDS
    word_bytes = (N_BITS+28+7)//8
    assert 15*full > YEAR*86400
    for check in (full, short):
        seconds = ((YEAR-76)*86400-full-check)/SUPPLY
        print("selector s, s/sign at 8 and 24, 320GB/s one-write seeds", float(seconds),
              float(seconds/8), float(seconds/24), seconds*320_000_000_000//word_bytes)
    print("seed bytes, one draw each bytes", word_bytes, word_bytes*SUPPLY)


def target():
    rows = list(orbit_rows(31))
    assert all(0 < b < a < BOUND for a, b in rows[1:])
    print("max normalized entry a", max(a for a, b in rows))
    mass = reciprocal_mass()
    for m in (8, 24, 31):
        for lower in (BOUND, 2**31, THRESHOLD):
            chi, point = moments(m, lower)
            print("m, kernel bound, chi^2, pointwise", m, lower, float(chi), float(point))
    # Every kernel at least 2^56 has either a single larger prime,
    # or at least two primes greater than B. Account for both.
    print("m=31, d>=2^56 chi^2", float(moments(31, 2**56)[0]))
    c8, delta8 = moments(8, 2**31)
    c24, _ = moments(24, 2**31)
    assert c24 < Q(199, 100) and delta8 < Q(17, 1000)
    for m, repeats, chi, lower in (
            (8, 1, c8, Q(749, 1000)),
            (8, 400000, exp_upper(400000*c8)-1, Q(148, 1000)),
            (24, 1, c24, Q(139, 1000))):
        # The prime's no-zero word is within 2^-90 of uniform.
        alpha = Q(3, 4)-Q(1, 2**90)
        assert (alpha-lower)**2 > alpha*(1-alpha)*chi
        kept = retention(m, repeats, 7_700_000, mass)
        assert lower*kept > Q(75, 1000)
        print("75% recall m, repeats, chi^2, no-zero, FPR floor, lift cap", m, repeats,
              float(chi), float(kept), float(lower*kept), float(Q(3, 4)/(lower*kept)))
    # Grant up to 15 complete tests even with all other phases free.
    h = 3_000_000
    for m, repeats, lower, missing, cap in (
            (8, 1, 2**31, 0, Q(24, 10000)),
            (8, 22050, 2**31, 0, Q(62, 1000)),
            (8, 190000, 2**31, 0, Q(41, 100)),
            (24, 1, THRESHOLD, EXCEPTIONS, Q(41, 100))):
        base, _ = moments(m, lower)
        chi = base if repeats == 1 else exp_upper(repeats*base)-1
        # For at most 1000 primes the expected usable count exceeds 3.5 million.
        raw = SUPPLY-1000-missing
        mean = raw*retention(m, repeats, raw, mass)
        assert mean > 3_500_000
        assert Q(SUPPLY, 4)/(mean-h)**2 < Q(1, 100_000)
        # alpha - sqrt(alpha*(1-alpha)*chi) > sqrt(15*(1+chi)/h)
        # at the cap, with increasing left side thereafter.
        variance = cap*(1-cap)*chi
        rhs = 15*(1+chi)/h
        gap = cap*cap-variance-rhs
        assert gap > 0 and gap*gap > 4*variance*rhs
        assert cap >= Q(1, 2) or 4*cap*(1-cap) > chi*(1-2*cap)**2
        prime_error = repeats*(moments(m, 2**256, False)[0]+Q(2*(2*m-1), 2**256))
        assert prime_error < Q(1, 2**195)
        chance = SUPPLY*UPPER*(cap+Q(1, 100000)+Q(1, 2**90))
        print("swap m, repeats, chi^2, mean floor, alpha cap, modeled success ceiling",
              m, repeats, float(chi), float(mean), float(cap), float(chance))
        assert chance < Q(48, 100)
    # For a single eight-sign word use the stronger pointwise bound.
    # The variance of the number of zero events is at most its mean.
    headroom = SUPPLY-500_000-7_200_000-15*mass
    bad = 15*mass/headroom**2
    point_cap = Q(15, 7_200_000)*(1+delta8)/(1-delta8)
    assert 500_000*point_cap > 1
    print("one 8-sign word: pointwise cap, zero loss, success ceiling",
          float(point_cap), float(bad), float(SUPPLY*UPPER*(point_cap+bad+Q(1, 2**90))))


if __name__ == "__main__":
    audit()
    check_swap()
    target()
    prices()

