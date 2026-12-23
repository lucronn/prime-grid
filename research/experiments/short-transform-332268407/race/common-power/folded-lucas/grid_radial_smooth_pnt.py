"""Arb checks for BMOR bounds on smooth moduli with one possible exception."""
from math import prod

from flint import arb, ctx

from grid_radial_common_density import N, PRIMES

MAX_BITS = 3524
MAX_SMALL_CONDUCTOR = 25_878_772_920


def estimates():
    two = arb(2)
    log_two = two.log()
    log_x = (N-1)*log_two
    log_bound = MAX_BITS*log_two
    r = arb("9.645908801")
    assert N == 332_192_810
    assert 500*arb(10).log() < log_x
    # Lemmas 6.10 and 6.11 at the smallest permitted x and largest modulus.
    assert 4*r*log_bound**2 < log_x < 4*r*(log_bound+log_two)**2
    t = (log_x/r).sqrt()
    assert t > 1
    ordinary = arb("1.4579") * two**MAX_BITS * t * (-t).exp()
    powers = arb("1.001") * two**MAX_BITS * (-log_x/2).exp()
    # McCurley uniqueness at the lcm of any two conductors <= 2^MAX_BITS.
    distance = 1/(2*r*log_bound)
    weak = arb("1.012") * (-log_x*distance).exp()
    assert ordinary < two**-3509 and powers < two**-100_000_000
    assert weak < two**-7049
    print("Upper modulus bits and t/2log(2)", MAX_BITS, t/(2*log_two))
    print("Log2 ordinary and weak-zero terms", ordinary.log()/log_two, weak.log()/log_two)

    # A modulus under 100000 lifts to a multiple below 200000 by powers
    # of two. The only potentially omitted prime is 2.
    assert 200_000 < 1 << MAX_BITS
    correction = 100_000*log_two*(-log_x).exp()
    assert correction < two**-100_000_000

    def exceptional(conductor):
        f = arb(conductor)
        return arb("1.012") * (-40*log_x/(f.sqrt()*f.log()**2)).exp()

    tiny = exceptional(800_000)
    assert tiny < two**-80_000
    assert 40/(arb(800_000).sqrt()*arb(800_000).log()**2) > distance
    base = ordinary + powers + weak + correction + tiny
    assert base < two**-3500

    for cutoff, bound, bits in ((23, 892_371_480, 1047),
                                (29, MAX_SMALL_CONDUCTOR, 143),
                                (31, 802_241_960_520, 19)):
        assert 8*prod(p for p in PRIMES if p <= cutoff) == bound
        estimate = base + exceptional(bound)
        assert estimate < two**-bits
        print("Odd support cutoff, conductor cap and log2 error",
              cutoff, bound, estimate.log()/log_two)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 160
    estimates()
