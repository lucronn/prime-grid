"""Half-divisor parity on the TF25 progression in trit_index.md."""

from fractions import Fraction as F
from math import expm1, isqrt, log1p

from eta import seventh
from overlap_check import factor
from primitive import divisors
from probe import LO
from structure import primes_through
from word_sigma import BLOCK, C, DEPTH, J, RATE, TAKE, UPPER, hit_lower
from word_sigma_rank import CUT, WIDTH
from zero_price import DENSITY, FREE, TAIL, allocation


def audit():
    length = 4096
    polynomial = seventh(length)
    trial = primes_through(isqrt(24*length))
    count = hits = primes = 0
    for j in range(length):
        n = 24*j+7
        ds = divisors(n)
        char = sum(1 if d % 3 == 1 else -1 for d in ds)
        bit = polynomial >> j & 1
        assert char % 4 == len(ds) % 4 == 2*bit
        parts = factor(n, trial)
        prime = parts == [(n, 1)]
        if prime:
            assert bit
        if bit:
            odd = [(p, e) for p, e in parts if e % 2]
            assert len(odd) == 1 and odd[0][1] % 4 == 1
            p = odd[0][0]
            assert p % 24 == 7 and isqrt(n//p)**2*p == n
        count += 1
        hits += bit
        primes += prime
    assert C % 24 == 7
    room = CUT - 49_323_715 - 2*(DEPTH+1)*WIDTH - (J//3).bit_length()-2
    assert room > 600_000
    print("coefficients, primes, composite hits, spare low bits", count, primes,
          hits-primes, room)


def lower(count, false):
    mean = BLOCK*F(62, 1000)/(2*DENSITY)
    loss = mean/(mean-count)**2+5*TAIL+false/2
    return hit_lower(count)-loss, loss


def prices():
    # Fixed w through 2^60 gives a prime progression of stride 2^(s+25) J.
    small = 1/(DENSITY*(FREE-120)*LO)
    large = F(BLOCK, 2**60-1)+TAIL
    false = small+large
    assert false < F(46, 10**9)
    print("BT prime cofactor, large squares, total", *map(float, (small, large, false)))
    # Successive differences of the paired moment terms dominate shortage loss.
    mean = BLOCK*F(62, 1000)/(2*DENSITY)
    assert RATE-TAKE*UPPER**2 > 2*mean/(mean-TAKE)**3
    for j in range(3, 20, 2):
        loss = F(j*j, 2*(BLOCK-j))
        assert (1-loss)*RATE**j > F(TAKE, j)*UPPER**(j+1)
    lo, hi = 0, TAKE
    while hi-lo > 1:
        mid = (hi+lo)//2
        if lower(mid, false)[0] >= F(1, 2):
            hi = mid
        else:
            lo = mid
    assert lower(lo, false)[0] < F(1, 2) <= lower(hi, false)[0]
    for count in (lo, hi, TAKE):
        value, loss = lower(count, false)
        print("cutoff, modeled chance, selection seconds at 1x, 2x, 3x",
              count, float(value), *(float(allocation(1, r)*TAKE/count) for r in (1, 2, 3)))
        print("common-rate mixtures", *(sum(-expm1(count*log1p(-float(RATE)*(1+sign*width)))
              for sign in (-1, 1))/2-float(loss) for width in (.25, .5, 1)))


if __name__ == "__main__":
    audit()
    prices()

