"""Integer and rational bounds for the continued-fraction cells in cf_sieve.md."""

from fractions import Fraction as Q
from math import ceil, exp, factorial, isqrt, prod

from overlap import SIEVE
from probe import DAYS, HI, LO, M, YEAR, check_constants
from regulator import BLOCK


STEP = 112_000_000
PRIMORIAL = 97_000_000
LEVEL = 7_500_000
LEADING = 4_000_000
RESIDUE = 1_000_000
GRID = 2_001_024
DISCREPANCY = 3_005_000
FREQUENCIES = 3_010_000
FIRST = 6_400_000
SECOND = 12_800_000


def prime_quotients(bits):
    """Sieve both counts and first moments at the floor quotients of 2^bits."""
    end = 2**bits
    small = range(1, isqrt(end)+1)
    keys = sorted(set(small).union(end//i for i in small), reverse=True)
    counts = {x: x-1 for x in keys}
    sums = {x: x*(x+1)//2-1 for x in keys}
    for p in range(2, isqrt(end)+1):
        if counts[p] == counts[p-1]:
            continue
        for x in keys:
            if x < p*p:
                break
            counts[x] -= counts[x//p] - counts[p-1]
            sums[x] -= p*(sums[x//p] - sums[p-1])
    return counts, sums


def primorial_bits(counts, sums):
    odd = [(counts[2**b]-counts[2**(b-1)], sums[2**b]-sums[2**(b-1)])
           for b in range(2, SIEVE+1)]
    count = sum(c for c, _ in odd)
    weight = sum(b*c for b, (c, _) in enumerate(odd, 2))
    normalized = sum(s << (SIEVE-b) for b, (_, s) in enumerate(odd, 2))
    # AM-GM on p / 2^ceil(log2 p) gives a common factor below 3/4.
    assert 4*normalized < 3*count*2**SIEVE and 4*3**5 < 4**5
    bound = weight - Q(2, 5)*count
    assert bound < PRIMORIAL and PRIMORIAL + 2*LEVEL <= STEP
    print("odd prime count, weighted bits, normalized sum, log2 product ceiling",
          count, weight, normalized, float(bound))


def sieve_density(counts, sums):
    """Bound the odd Euler product on the same quotient intervals."""
    end = 2**SIEVE
    cut = isqrt(end)
    small = [p for p in range(3, cut+1) if counts[p] > counts[p-1]]
    start = Q(prod(p-1 for p in small), prod(small))
    scale = 10**12
    lower = upper = 0
    for i in range(1, cut):
        a, b = end//(i+1), end//i
        c, s = counts[b]-counts[a], sums[b]-sums[a]
        if not c:
            continue
        lower += c*c*scale//s
        numerator = (a+b-1)*c-s
        denominator = (a-1)*(b-1)
        upper += (numerator*scale+denominator-1)//denominator
    assert 0 < lower < upper < scale
    lo = start * sum(Q(-upper, scale)**j/factorial(j) for j in range(12))
    hi = start * sum(Q(-lower, scale)**j/factorial(j) for j in range(11))
    print("Euler log interval units, survivor bounds", lower, upper, float(lo), float(hi))
    assert Q(62, 1000) < lo < hi < Q(1, 16)


def derivative_bounds():
    # Exponents are integral certificates. No integer of the target size is needed.
    length_bits = 50_000_000
    assert M - LEADING - STEP > length_bits
    assert 4*(STEP-1) - 3*M - RESIDUE > -68_000_000
    assert 8 + FREQUENCIES + FIRST + SECOND + 4*STEP - 3*M < -28_000_000
    assert 12*15 < 2**8 and 2**7 < 12**2
    # 1/L + 48 sqrt(lambda) + 8/(L sqrt(lambda)).
    assert length_bits-34_000_000 > 14_000_000 and 1+48+8 < 2**6
    assert 14_000_000-6 > SECOND and SECOND == 2*FIRST
    low_decay = FIRST//2 - 2
    assert 2*(1+FREQUENCIES*HI) < 2**23
    assert low_decay - 23 > DISCREPANCY + 3
    # 1024 independent small uniform displacements smooth the majorant.
    smoothing = DISCREPANCY+2
    assert 1024*(FREQUENCIES-smoothing-10) > DISCREPANCY+3
    assert DISCREPANCY - RESIDUE - GRID == 3976
    assert M - LEADING - PRIMORIAL - RESIDUE - GRID > 62_000_001


def selection_bounds():
    check_constants()
    # Rounding error after division by the conditioned cell size is < 2^-3900.
    assert (1+LEVEL*HI)**3 < 2**68
    cap = 2/(Q(62, 1000)*LEVEL*LO) + Q(1, 2**3800)
    assert cap < Q(6206, 10**9)
    # A translated rational cut can cross only within two grid spacings.
    assert BLOCK < 2**28 and 3*BLOCK < 2**29
    assert LEADING - 29 > GRID
    assert 3 + 2*RESIDUE + 28 + 40 - GRID <= -953
    assert 28 + 40 + LEADING - M < -953
    risk = Q(1, 2**952)
    assert 12*cap + risk < Q(745, 10**7)
    tests = ceil((Q(1, 2)-risk)/cap)
    prior = exp(0.5772156649015329) * SIEVE / (2*M)
    print("prime cap, ratio to TF26 model, 12-test cap", float(cap),
          float(cap)/prior, float(12*cap + risk))
    print("minimum full tests and T4-years with replay", tests, float((tests+1)*DAYS/YEAR))
    assert (YEAR-DAYS)//DAYS == 12


def regulator_price():
    """Reprice the still hypothetical estimator using the tighter sieve interval."""
    for raw in (112_000_000, BLOCK):
        gap = 100_000
        low = raw*62//1000-gap
        high = raw//16+gap
        risk = Q(raw, 16*gap**2) + Q(1, 2**254)
        rate = Q(178, 100)*SIEVE*low*Q(3, 4)/(2*M)
        success = 1 - 1/sum(rate**j/factorial(j) for j in range(14)) - risk
        seconds = (YEAR - 75 - 2*DAYS)*86400/high
        print("regulator scenario: raw, supply, conditional success, seconds",
              raw, low, high, float(success), float(seconds))
        assert success > Q(51, 100)


if __name__ == "__main__":
    counts, sums = prime_quotients(SIEVE)
    primorial_bits(counts, sums)
    sieve_density(counts, sums)
    derivative_bounds()
    selection_bounds()
    regulator_price()
