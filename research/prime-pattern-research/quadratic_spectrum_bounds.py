"""Finite constants for the planar Fourier bound and its absolute-error ceiling."""

from fractions import Fraction as Q
from math import isqrt

from probe import HI, LO
from quadratic_single_bounds import B, LIVE, M, N
from quadratic_support import exp_interval
from structure import primes_through


def split_quotients(bits):
    """Count and sum split primes on floor quotients, tracking both odd classes."""
    end = 2**bits
    small = range(1, isqrt(end)+1)
    keys = sorted(set(small).union(end//i for i in small), reverse=True)
    # The two classes are +1 and -1 under the character of two.
    tables = [{}, {}]
    for x in keys:
        for group, residues in enumerate(((1, 7), (3, 5))):
            count = total = -int(group == 0)  # remove 1
            for r in residues:
                length = (x+8-r)//8
                count += length
                total += length*(r+4*(length-1))
            tables[group][x] = (count, total)
    for p in range(3, isqrt(end)+1, 2):
        sign = int(p % 8 in (3, 5))
        if tables[sign][p] == tables[sign][p-1]:
            continue
        for x in keys:
            if x < p*p:
                break
            for group in (0, 1):
                source = tables[group ^ sign]
                count, total = tables[group][x]
                a, b = source[x//p]
                c, d = source[p-1]
                tables[group][x] = count-(a-c), total-p*(b-d)
    return tables


def wheel():
    small = split_quotients(12)
    primes = primes_through(2**12)[1:]
    for group, table in enumerate(small):
        for limit, pair in table.items():
            chosen = [p for p in primes if p <= limit and int(p % 8 in (3, 5)) == group]
            assert pair == (len(chosen), sum(chosen))
    split, inert = split_quotients(25)
    assert split[B][0] == 1_031_727 and split[B][0]+inert[B][0] == 2_063_688
    count = split[B][0]
    weight = 0
    mean_sum = Q()
    for j in range(2, 26):
        n, s = split[2**j]
        m, t = split[2**(j-1)]
        weight += j*(n-m)
        mean_sum += Q(s-t, 2**j)
    # Bound log2(x) on 1/2..1 by the chord and the tangent at 3/4.
    assert 3**1000 < 2**1585
    slope_term = Q(4, 3)*mean_sum-count
    lower = weight+2*(mean_sum-count)
    upper = weight-Q(415, 1000)*count+max(slope_term/LO, slope_term/HI)
    assert 24_100_000 < lower < upper < 24_228_000
    print("Small quotients, count, bit sum, log2 L bounds", 2*len(small[0]), count, weight,
          float(lower), float(upper))


def projection():
    half_product = Q(785*623*1110, 2*1000**3)
    part1 = exp_interval(Q(853_520_605_535, 10**12)+Q(84, 10**6))[1]
    overhead = (Q(1234, 1000)*part1)**2
    for bits in (1_200_000, 2_400_000, 2_800_000, 3_070_000, 4_500_000):
        normalization = (half_product*bits*LO-288)/overhead
        charge = Q(100004, 100000)*(1+Q(1, 2**80))*LIVE/normalization
        if bits == 4_500_000:
            assert charge/256 > Q(1, 2)
            print("Normalization alone at 4.5M, eight bits", float(charge/256))
            continue
        assert charge/1024 < Q(1, 2)
        if bits >= 2_400_000:
            assert charge/512 < Q(1, 2)
        print("Bits, G lower, cap for 10, 9 and 8 hidden bits", bits, float(normalization),
              float(charge/1024), float(charge/512), float(charge/256))


def planar_cost():
    H = M//2-1
    T = N//2-M//2
    scale = 100_401+100_025+25*129
    assert scale == 203_651 and H == 55_365_474 and T == 27_682_736
    for y, wheel_upper in ((2_400_000, 24_659_582), (2_800_000, 24_250_000),
                           (3_070_000, 24_228_000)):
        J = wheel_upper+25
        assert 1+HI*(H+J) < 2**26 and 1+HI*J < 2**25 and H+1 < 2**26
        log_bits = 21 if y <= 2_800_000 else 22
        assert 1+HI*y < 2**log_bits
        # Summing the three terms after volume normalization and scaling S.
        quartic = H+2*J-4*T+4*scale
        cubic = Q(H+3*J, 2)-3*T+3*scale+4*y
        quadratic = J-2*T+2*scale+4*y
        common = 12+6+2*26+25+26+2+1+2*y+28*log_bits+3233+400_100
        if y == 3_070_000:
            common -= 400_000
            uncancelled = max(quartic, cubic, quadratic)+common
            print("Exact volume and density only, log error", float(uncancelled))
            assert uncancelled > 0
            quartic -= 99_998
            cubic -= 49_999
        cost = max(quartic, cubic, quadratic)+common
        print("Sieve bits, quartic, cubic, quadratic, global log error",
              y, quartic, float(cubic), quadratic, float(cost))
        assert cost < -20_000


def central_modes():
    H = M//2-1
    T = N//2-M//2
    det_low = H+2*24_100_000
    det_high = H+2*(24_250_000+25)
    # Use the actual determinant in S=T det^(-1/4) 2^(-100).
    assert T-Q(det_high, 4)-100 > 0 and T-Q(det_low, 4)-100 < 2_000_000
    assert 4160*(H+1)*2**27*2**25*9 < 2**100
    assert H//2 > 400
    y = 2_800_000
    ray_bits = 3_800_001
    # Four successive minima, 1/(128T) central box and p p' > Y²/8.
    assert ray_bits+2+300-Q(det_low, 4)+T+7 < 2*y-3
    # The index of the four independent vectors is at most 24, a unit modulo pp'.
    assert y-2 > 5 and 24 < 2**5
    # Nonprimitive fraction <= sum n^-4 for n >= 2, bounded by the first
    # two terms and a decreasing integral from 3.
    assert Q(1, 16)+Q(1, 81)+Q(1, 81) < Q(1, 10)
    print("Typical central direction log2 lower", 4*ray_bits-1)
    width = 650_000
    numerator = H+24_250_025+width+2+300-Q(det_low, 4)
    assert 4*numerator+8 < 100*(y-2)
    assert 4*width+7 < y-26
    print("Generic box log size, total absolute upper exponent",
          4*width, 4*width+2*y+1-4*(2*y-3))
    y = 4_500_000
    assert 1+HI*y < 2**22
    assert 2*y-3+Q(det_low, 4)-T > 20
    # Each of the two disjoint prime intervals contains at least 2^(y-26) primes.
    assert Q(y, y-2) < Q(101, 100)
    assert (1-Q(1256, 1000)*Q(101, 100)/2)/2 > Q(1, 16)
    assert HI*y < 2**22
    exponent = det_low-4*T-32-2+2*(y-26)-2*36*22
    print("Central absolute Fourier mass log2 lower at 4.5M", exponent)
    assert exponent > 1_800_000

    y = 4_700_000
    J = 24_250_025
    single = max(H+2*J-4*T, Q(H+3*J, 2)-3*T+2*y, J-2*T+2*y)
    assert single+y+128 < -2_000_000
    assert 1+HI*y < 2**22
    ideal_mass = det_low-4*T-32-2+2*(y-27)-2*36*22
    assert ideal_mass > 2_230_000
    print("One ideal log count upper, two-ideal log absolute mass lower",
          float(single+y+128), ideal_mass)


if __name__ == "__main__":
    wheel()
    projection()
    planar_cost()
    central_modes()

