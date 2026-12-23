"""Exact risk, determinant and traffic certificates for literal_paths.md."""

from fractions import Fraction as Q
from math import ceil, exp, expm1, log1p

from overlap import SIEVE
from probe import DAYS, HI, LO, M, YEAR
from regulator import BLOCK
from relation_bounds import BANDWIDTH, DISCOUNT, HEIGHT, TRIALS, log2_upper


def order_bounds():
    """Cost exponents bound the probabilities without allocating D = 2^m."""
    # Distinct factors above 180, and a square divisor d² with d > 2^192.
    assert 10*(1+M*HI) < 2**31
    assert 31-181 == -150
    assert 130-M//2 < -252
    assert 4-256 == -252
    # Bad order across all bases and all dyadic prime bands.
    assert 20*(M+1) < 2**32
    assert 32+100-2*192 == -252
    # Euler-product estimate for primes repeated among the p_i-1.
    assert 2**3*3**4 > 5**4  # 2^(-3/4) < 3/5
    assert 4096**3 == 512**4
    assert 180 * 32 * Q(5, 2) == 14_400
    y = Q(180, 511)
    assert 1+y+y*y/(2*(1-y/3)) < Q(3, 2)
    assert (180*Q(512, 511))**2 * Q(3, 4) < 25_000
    assert 1+M*HI < 2**27 and 5*180 < 2**10
    moment_bits = (14_400+Q(50_000, 64))/LO + 27*180+10
    assert moment_bits < 27_000
    # Markov at 2^120000 using a fourth root, then combine all risks.
    risk = Q(1, 2**150) + Q(1, 2**192) + Q(3, 2**252) + Q(1, 2**3000)
    assert risk < Q(1, 2**149)
    assert BLOCK*2**40*risk < Q(1, 2**81)
    bits = Q(2*M-1-384, 6)-180*192-120_000
    assert bits > 55_000_000
    print("moment bits, signed-order bits, raw failure bound", float(moment_bits),
          float(bits), float(risk))


def graph_integral():
    """Integrate the label count using right endpoints of the height bins."""
    coefficient = Q(0)
    for k in range(3, 129):
        upper = ceil(1024*2**(23/k))
        assert upper**k >= 2**(10*k+23)
        divisor = Q(3, 2) + Q(1, (k-1)//2) + Q(upper, 2048)
        width = Q(1, k*(k+1)) if k < 128 else Q(1, 128)
        coefficient += width/divisor
    assert coefficient > Q(5134, 100_000)
    print("graph integral coefficient", float(coefficient))
    return coefficient


def size_bounds():
    integral = graph_integral()
    for power, rank, gigabytes in ((M-1, 8_300_000, 8800),
                                   (55_000_000, 2_740_000, 2900),
                                   (51_500_000, 2_560_000, 2700)):
        net = power-DISCOUNT
        # If r < rank then t = r or r+1 is at most rank.
        bits = 8*10**9*gigabytes
        assert rank < net*LO and rank < 2**23
        assert rank*log2_upper(Q(3*bits, 26*rank)) < net
        charged = rank*HEIGHT*integral/2
        assert charged > bits
        print("order/exponent bits, rank cutoff, graph TB, overall TB",
              power, rank, float(charged/(8*10**12)), gigabytes/1000)


def price():
    seconds = Q(29*10**11, BANDWIDTH)
    prior = exp(0.5772156649015329)*SIEVE/(2*M)
    print("complete path seconds, bandwidth years and including replay + 75 days",
          float(seconds), float(TRIALS*seconds/(YEAR*86400)),
          float((TRIALS*seconds/86400+DAYS+75)/YEAR))
    for reserve in (0, 75+DAYS):
        count = (YEAR-reserve)*86400//seconds
        # The upper endpoint uses the same exponential constant bound as probe.py.
        union = count*Q(1782, 1000)*SIEVE/(2*M) + Q(1, 2**81)
        assert union < Q(1, 2)
        print("reserve days, paths, independent model, marginal union cap",
              float(reserve), count, -expm1(count*log1p(-prior)), float(union))


if __name__ == "__main__":
    order_bounds()
    size_bounds()
    price()
