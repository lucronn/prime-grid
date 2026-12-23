"""A larger sieve for square values A + B*x^t on the weighted short-prime bank."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, log, prod

from cubic_short import BITS, TICKETS, X
from dyadic import N_BITS
from eta import SUPPLY
from probe import HI, LO
from structure import primes_through


def local_checks():
    counts = Counter()
    for p in primes_through(127)[1:]:
        squares = {x*x % p for x in range(p)}
        for t in range(1, 32, 2):
            g = gcd(t, p-1)
            powers = Counter(pow(x, t, p) for x in range(1, p))
            assert powers == Counter(pow(x, g, p) for x in range(1, p))
            counts["power maps"] += 1
            for a in (-127, 7*175, -511, 0):
                for b in (-17, -1, 1, 19):
                    ok = sum((a+b*pow(x, t, p)) % p in squares for x in range(1, p))
                    if b % p == 0:
                        assert ok == (p-1)*int(a % p in squares)
                        counts["bad coefficient"] += 1
                        continue
                    if a % p == 0:
                        assert 2*ok == p-1
                        counts["zero constant"] += 1
                    else:
                        excess = 2*ok-(p-1)-2-(g-1)
                        assert excess <= 0 or excess**2 <= (g-1)**2*p
                        counts["Jacobi estimates"] += 1
                        counts["zero allowed"] += (-a*pow(b, -1, p)) % p in powers
    print("local", dict(counts))


def difference_checks():
    counts = Counter()
    for limit in (63, 127, 255):
        primes = primes_through(isqrt(limit))
        for a in (-1, -7, -127, 175, 7*127):
            for b in (1, 4, 7, -1, -4):
                for t in (1, 3, 5):
                    candidates = [x for x in range(1, limit+1)
                                  if a+b*x**t >= 0 and isqrt(a+b*x**t)**2 == a+b*x**t]
                    if len(candidates) < 2:
                        continue
                    size = len(candidates)
                    differences = prod(y-x for x, y in combinations(candidates, 2))
                    lower = 1
                    weighted = 0
                    for p in primes:
                        groups = Counter(x % p for x in candidates)
                        pairs = sum(z*(z-1)//2 for z in groups.values())
                        assert (2*pairs+size)*len(groups) >= size*size
                        lower *= p**pairs
                        weighted += (size/len(groups)-1)*log(p)
                        counts["residue counts"] += 1
                    assert differences % lower == 0
                    assert lower <= differences < limit**(size*(size-1)//2)
                    assert weighted <= (size-1)*log(limit)
                    counts["sets"] += 1
                    counts["pairs"] += size*(size-1)//2
    print("larger sieve", dict(counts))


def constants():
    # For odd p, maximize (1+e*(1-1/p))/p^(e/4). Successive ratios decrease.
    cap = Q(1)
    for p, exponent in ((3, 2), (5, 1), (7, 1), (11, 1), (13, 1), (17, 0)):
        step = 1-Q(1, p)
        peak = 1+exponent*step
        assert (peak+step)**4 <= p*peak**4
        assert not exponent or peak**4 >= p*(peak-step)**4
        cap *= peak**4/p**exponent
    assert cap < 16
    assert Q(3, 2)+12*HI < 10

    # Uniform losses in the Gallagher denominator. W is in [32,4096].
    small = 2*HI-1+(1+10*HI)/1024+(4*HI+5*HI+Q(1, 32)+1)/32
    assert small < Q(64, 100)
    coefficient = BITS*HI/1024
    assert coefficient < Q(130, 1000)
    constant = 4*(10*HI+Q(1, 1024)+1)/1024
    assert constant < Q(31, 1000)
    assert (1+Q(1, 2048)+Q(1, 32)) < Q(1032, 1000)
    progression = Q(1032, 1000)*(3*(24*HI+Q(1, 2**24))+4)/32
    assert progression < Q(1739, 1000)
    denominator = 8*LO-(2+Q(64, 100)+coefficient+constant+progression)
    assert denominator > 1

    # Layer cake over t-t^3 up to its value at 1/sqrt(7).
    def primitive(square):
        return square/2-3*square**2/4

    area = primitive(Q(4, 7))-primitive(Q(1))-2*primitive(Q(1, 7))
    assert area == Q(5, 28)
    log_x = BITS*HI
    lower_mass = area*LO-(3*HI+log_x+(1 << 96)*log_x)/X-Q(268, TICKETS)
    assert lower_mass > Q(123, 1000) and Q(385, 1000)/lower_mass < Q(314, 100)
    atom = Q(314, 100)*log_x/X
    small_draw = (1 << 112)*atom
    assert small_draw < Q(1, 2**71)
    # The average of ceil(32 D_t) is below 321. The two signs are fixed by D.
    fixed = atom*(N_BITS//2+1)*(1 << 23)*2*HI*16*321*(1 << 96)
    assert fixed < Q(524, 10**10)
    print("denominator, rounded mass, small-draw risk, fixed union",
          *map(float, (denominator, lower_mass, small_draw, fixed)))
    for size in (1, 16, 64, 128, 256):
        risk = small_draw+fixed*98*2*size**2
        print("max c and s, draw, any of 32, all 32", size, float(risk),
              float(min(1, 32*risk)), float(risk**32))
    # Normalize the fraction c/s. Also allow either sign at the near-square D.
    # For the expanded menu double Q and charge the larger small-draw tail once.
    improved_denominator = denominator+2*LO
    assert improved_denominator > Q(239, 100)
    for bits in (4, 6, 7, 8, 9):
        odds = range(1, (1 << bits)+1, 2)
        fractions = sum(gcd(c, s) == 1 for c in odds for s in odds)
        shift_factor = 1+Q(2*bits, N_BITS//2+1)
        risk = 2*small_draw+2*fixed*99*2*fractions*shift_factor/improved_denominator
        assert SUPPLY*risk**32 < Q(15, 100000)
        print("bits, fractions, expanded draw, all, mask", bits, fractions,
              float(risk), float(risk**32), float(SUPPLY*risk**32))
    least = (((N_BITS-1)//2-29)//BITS+1) | 1
    assert least == 865087
    print("least positive odd power at s=1, doubling steps", least, (least-1).bit_length())


if __name__ == "__main__":
    local_checks()
    difference_checks()
    constants()
