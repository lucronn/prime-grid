"""Independent TF25 reciprocal sieve for the one-word schedule.

Run: /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_one_word_check.py
Only sieve primes through floor(sqrt(Y)). Work on quotient keys of Y itself,
using outward-rounded reciprocal sums instead of binning ordinary prime sums.
"""

from fractions import Fraction as F
from math import factorial, isqrt, prod


Y = 1 << 25
ROOT = isqrt(Y)
GRID = 1 << 64


def log_floor(x, y):
    """Lower grid integer for log(x/y), accurate within 25 grid units."""
    assert y <= x <= 2*y
    u, v = x-y, x+y
    # First 24 terms of 2 atanh(u/v), ratio at most 1/3.
    # Each rounding costs <1 and the remaining geometric tail costs <1.
    return sum((2*GRID*u**i)//(i*v**i) for i in range(1, 48, 2))


def wheel():
    keys = sorted(set(range(1, ROOT+1)).union(Y//i for i in range(1, ROOT+1)),
                  reverse=True)
    lo, hi = {1: 0}, {1: 0}
    prime = [True]*(ROOT+1)
    for i in range(2, ROOT+1):
        lo[i] = lo[i-1]+GRID//i
        hi[i] = hi[i-1]-(-GRID//i)
        if prime[i]:
            for j in range(i*i, ROOT+1, i):
                prime[j] = False

    log2 = log_floor(2, 1)
    for x in keys:
        if x <= ROOT:
            break
        k = (x//ROOT).bit_length()-1
        # H_x - H_r equals log(x/r)+(1/x-1/r)/2 plus the trapezoid
        # error for 1/t. Its kernel is between 0 and 1/8, so the
        # error is at most (1/r²-1/x²)/8.
        base = k*log2+log_floor(x, ROOT << k)+GRID*(ROOT-x)//(2*ROOT*x)
        lo[x] = lo[ROOT]+base
        hi[x] = hi[ROOT]+base+25*(k+1)+1+GRID//(8*ROOT*ROOT)+1

    primes = [i for i in range(2, ROOT+1) if prime[i]]
    for p in primes:
        for x in keys:
            if x < p*p:
                break
            # Remove composites with least prime p. Descending x uses the
            # previous stage at both smaller arguments, including p-1.
            lo[x] += (lo[p-1]-hi[x//p])//p
            hi[x] -= (lo[x//p]-hi[p-1])//p

    lower = lo[Y]-hi[ROOT]
    upper = hi[Y]-lo[ROOT]
    for v, u in zip(keys, keys[1:]):
        if v <= ROOT:
            break
        # For u < p <= v, the terms beyond 1/p in -log(1-1/p)
        # lie between (1/p)/(2v) and (1/p)/(2u).
        lower += max(0, lo[v]-hi[u])//(2*v)
        upper -= -(hi[v]-lo[u])//(2*u)
    assert 0 < lower < upper < GRID
    start = F(prod(p-1 for p in primes), prod(primes))

    def truncated(z, degree):
        return start*sum(F(-z, GRID)**k/factorial(k) for k in range(degree+1))

    v_low = truncated(upper, 15)
    v_high = truncated(lower, 14)
    print("Small primes, tail log numerators, V bounds in 1e-14 units",
          len(primes), lower, upper, int(v_low*10**14), int(v_high*10**14)+1)
    return v_low, v_high


def check():
    v_low, v_high = wheel()
    log2 = log_floor(2, 1)
    low = 1/(v_high*332_192_831*F(log2+25, GRID))
    high = 1/(v_low*332_192_807*F(log2, GRID))
    assert 1/v_low < 31
    tail = F(4, 25*Y)+F(1, Y**2-1)
    # Round the tiny endpoint, GRH and progression corrections up by
    # 2^-100 per slot. The inverse wheel bound 31 has additional slack.
    charge = F(62, 171_000_000-120)*F(GRID, log2)*tail+F(1, 2**60)+F(1, 2**100)
    for n in (7_460_379, round(2/(low+high))):
        debit = n*charge
        excess = F(n, 2)*low**2-max((1-n*low)**2, (1-n*high)**2)/2-debit
        assert excess > F("4.83e-8")
        print("n, inverse endpoints, debit, excess over half",
              n, float(1/high), float(1/low), float(debit), float(excess))


if __name__ == "__main__":
    check()
