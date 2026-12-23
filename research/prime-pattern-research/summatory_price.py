"""Conditional AP prices and a uniform-test lower bound after a free TF80 screen."""

from fractions import Fraction as F
from math import comb, factorial, isqrt

from divisor_product import fields
from divisor_tags import alias_bound, one_or_two
from probe import HI, LO, YEAR
from word_sigma import (BLOCK, HIGH_BITS, K_BITS, MIN_BLOCK_BITS, PROOF, Q, RATE, TAKE,
                        UPPER, errors, hit_lower)


PRIMORIAL_BITS = 49_323_715
HALF = (HIGH_BITS+1)//2
OPTIMUM = isqrt(2*RATE.denominator**2//RATE.numerator**2)
DRAW = F(1, 2**128)


def prices():
    short, false = errors()
    primes = fields(Q)
    aliases = alias_bound(primes)
    assert BLOCK*HIGH_BITS+1 < (Q-1)//2
    mean_cap = BLOCK*F(22_826_339, 10**8)
    upper_limit = 7_900_000
    excess = mean_cap/(upper_limit-mean_cap)**2+DRAW
    count_bound = min(one_or_two(n, max_size=n+9999)
                      for n in range(TAKE, upper_limit, 10_000))
    raw = count_bound-short-excess-false-aliases-DRAW
    assert raw > F(1, 2)
    print("all survivors: excess tail, count bound, adjusted",
          *map(float, (excess, count_bound, raw)))
    print("raw bytes, adjusted bits saved below, tag bytes, power products",
          (BLOCK*HIGH_BITS+7)//8, 25*BLOCK, 38*upper_limit,
          upper_limit*sum(2*p.bit_length() for p in primes))
    # Lower bound for full slabs even if a whole step is lost at either end.
    free = K_BITS-PRIMORIAL_BITS-25-1
    assert free > HALF+128 and free > (Q*primes[0]*primes[1]).bit_length()+128
    print("minimum free bits, optimum floor, original conditional", free, OPTIMUM, float(one_or_two()))
    for h in (TAKE, 1 << 23, OPTIMUM, OPTIMUM+1, BLOCK):
        bad = 2*h*((1+HALF*HI)/(Q-1)+DRAW)
        hit = one_or_two(h) if h < BLOCK else hit_lower(h)
        queries = 1 if h < BLOCK else 1+(h-1).bit_length()
        risk = bad+DRAW+(aliases if h < BLOCK else 0)
        room = (YEAR-76)*86400-F(BLOCK, 1000)-2*PROOF
        print("h, conditional, adjusted, query days, seconds/input, index bytes",
              h, float(hit), float(hit-risk), float(room/(86400*queries)),
              float(room/h), (h*HIGH_BITS+7)//8)
    print("h at most, tag bytes, tag multiplies, retry query days",
          OPTIMUM+1, 38*(OPTIMUM+1), (OPTIMUM+1)*sum(2*p.bit_length() for p in primes),
          float((room-PROOF)/(2*86400)))


def thinning(t, size, shortage):
    bound = shortage
    for j in range(1, 20):
        ratio = F(comb(TAKE, j)*comb(t, j), comb(size, j))
        if j % 2:
            bound += ratio*UPPER**j
        else:
            loss = F(j*j, 2*(BLOCK-j))
            bound -= ratio*RATE**j*(1-loss)
    return bound


def free_screen():
    # Rosser and Schoenfeld, Theorem 8, on the two reciprocal Mertens products.
    density = F(25, 80)*(1-1/(2*(25*LO)**2))/(1+1/(2*(80*LO)**2))
    assert density > F(3119, 10000)
    # Sum_{B<p<=2^80} 1/p <= -log(density) < 19/16.
    assert density*sum(F(19, 16)**k/factorial(k) for k in range(9)) > 1
    assert MIN_BLOCK_BITS-PRIMORIAL_BITS > 153_000_000
    assert 257*2**(84*256) < 2**(153_000-600)  # use only 153k free bits here
    error = F(19**256, factorial(256))+F(1, 2**600)
    assert (2*TAKE)**16 * error < F(1, 2**200)
    mean = TAKE*F(3119, 10000)
    size = 2_168_000
    # e^8.01 < 3012, and cosh bounds the absolute sixteenth moment.
    assert sum(F(801, 100)**k/factorial(k) for k in range(41))+1 < 3012
    assert F(801, 100)**41/factorial(41)*2 < 1
    assert F(factorial(16)*3012, 4**16) < 15_000_000
    assert 8/(1-F(4, 3*isqrt(int(mean)))) < F(801, 100)
    tail = (15_000_000*mean**8+F(1, 2**200))/(mean-size)**16
    shortage = F(1, 10**9)
    assert tail < shortage
    for j in range(1, 19, 2):
        ratio = TAKE*UPPER*(UPPER/RATE)**j/(1-F(19**2, 2*(BLOCK-19)))
        assert ratio/j < F(94, 100)
    assert 36*TAKE*UPPER/size+shortage < F(1, 2)
    lo, hi = 36, size
    while hi-lo > 1:
        mid = (lo+hi)//2
        if thinning(mid, size, shortage) < F(1, 2):
            lo = mid
        else:
            hi = mid
    assert 2**80/(80*HI) > 10**15*204*86400
    print("TF80 density, shortage, five tests", float(density), float(tail),
          float(5*TAKE*UPPER/size+shortage))
    print("last excluded, next, bounds, years plus replay", lo, hi,
          float(thinning(lo, size, shortage)), float(thinning(hi, size, shortage)),
          float((hi+1)*PROOF/(YEAR*86400)))


if __name__ == "__main__":
    prices()
    free_screen()
