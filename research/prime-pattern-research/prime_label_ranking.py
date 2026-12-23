"""Bounds on ranking all labels and exact tests of the carry and Hamming summaries."""

from collections import Counter
from fractions import Fraction as F
from math import comb, exp, log, pi, prod, sqrt

from prime_selector_correction import HALF, physical_bound
from probe import HI
from structure import primes_through
from torsion_word import exp_lower


def rank_cost():
    n, k, d = 1 << 24, 6, 36_000
    rate = F(d*d, n)
    head = term = F(1)
    for i in range(1, k):
        term *= 3+F(d*(d+1), i*(n-k))
        head += term
    power = 2*(k-1)
    assert rate > power
    tail = 1+power/(rate-power+1)
    assert head**2*tail*2**60 < exp_lower(rate/16)**16
    delta = F(1, 2**30)
    assert 2*65535**2 > 140*HI*HALF
    assert 2*21*n < 2**30
    for free, a, comparison in ((0, 1_750_000, 182), (16_000_000, 1_400_000, 144),
                                (32_000_000, 1_080_000, 108)):
        degree = d-1
        inputs = n << comparison
        rank_bits = degree*((3*(inputs+degree)+degree-1)//degree).bit_length()
        cost = 16_000+24+rank_bits
        assert cost <= 4*a-192
        one = physical_bound(free, a, k)
        cap = one*(k+2*n*delta)+F(1, 2**110)
        assert cap < F(1, 2)
        print("comparison log rank, total exponent, clipped cap", comparison, cost, float(cap))


def rotated_distance(n, width, lag):
    mask = (1 << width)-1
    rotated = (n << lag & mask) | (n >> (width-lag))
    return (n ^ rotated).bit_count()


def internal_count(word, width, lag):
    return ((word ^ (word >> lag)) & ((1 << (width-lag))-1)).bit_count()


def combine(low_count, top, bottom, high, width, lag):
    boundary = (1 << lag)-1
    inside = internal_count(high, width, lag)
    crossing = (top ^ (high & boundary)).bit_count()
    wrap = ((high >> (width-lag)) ^ bottom).bit_count()
    return low_count+inside+crossing+wrap


def carry_control():
    stats = Counter()
    for half, fixed, wheel in ((6, 5, 15), (8, 6, 105)):
        mask = (1 << half)-1
        static = (1 << (fixed-1))-1
        split = fixed+half
        width = split+half+wheel.bit_length()+3
        for slot in (0, 1, 3, 7):
            shift = 1+(17+slot*31)*wheel
            high0, low0 = divmod(shift, 1 << half)
            for x in range(1 << half):
                common, residual = divmod(wheel*x, 1 << half)
                carry, moving = divmod(low0+residual, 1 << half)
                assert carry in (0, 1)
                low = static+(moving << fixed)
                assert low == static+(((shift+wheel*x) & mask) << fixed)
                for y in (0, 13, mask):
                    high = high0+common+carry+wheel*y
                    label = static+((shift+wheel*(x+(y << half))) << fixed)
                    assert high << split | low == label
                    assert label.bit_count() == low.bit_count()+high.bit_count()
                    stats["labels"] += 1
                    stats["omit common"] += common != 0
                    stats["omit individual"] += carry
                    for lag in (1, 2, 4):
                        top = low >> (split-lag)
                        bottom = static & ((1 << lag)-1)
                        count = internal_count(low, split, lag)
                        total = combine(count, top, bottom, high, width-split, lag)
                        assert total == rotated_distance(label, width, lag)
                        stats["distances"] += 1
                        stats["omit crossings"] += total != count+internal_count(high, width-split, lag)
            for lag in (1, 2, 4):
                counts = Counter()
                for x in range(1 << half):
                    moving = (low0+wheel*x) & mask
                    low = static+(moving << fixed)
                    counts[internal_count(low, split, lag)-internal_count(static, fixed, lag)] += 1
                assert counts == {i: comb(half, i) for i in range(half+1)}
                stats["binomial laws"] += 1
    assert all(stats[control] for control in ("omit common", "omit individual", "omit crossings"))
    print("carry controls", dict(stats))


def companion_checks():
    primes = primes_through(1129)
    ratio = prod(F(p, p-1) for p in primes)
    assert prod(primes).bit_length() == 1591 and ratio < F("12.59690")
    n = 2*HALF+1
    for extra, start, level, bound in ((0, 10, 36_000_000, 3.04e-6),
                                       (256, 10, 36_000_000, 3.11e-6),
                                       (1_000_000, 6400, 39_000_000, .00176),
                                       (20_000_000, 150_000, 30_000_000, .0535)):
        first = 245 if start == 10 else start+1
        divisor = 144 if extra == 20_000_000 else 163
        assert n-extra-2_000_000 >= 1_000_000*divisor
        initial = 4+F(extra+2*first, divisor)-(first-1)*(1-F(2, start))
        final = 4+extra+4*level-HALF+500_000
        if start == 10:
            final += 131_072-F(7, 8)*(2*level-1)
            cap = float(ratio)*exp(extra/(10*1128))/(level*log(2))
        else:
            final -= (2*level-1)*(1-F(2, start))
            cap = 1.782*start*(1+.5/(start*log(2))**2)*exp(2**-50)/level
        assert initial < -170 and final < -1_000_000 and 6*cap*(1+2**-40) < bound
    assert pi*pi/32*320_000*(1/80-4**-12) > 1500*log(2)
    for fresh, width, cutoff, z, eta in ((76_000_000, 1846, 16384, 1048576, F(".47")),
                                          (54_000_000, 34358, 65536, 4194304, F(".37"))):
        assert F(fresh, n-width-4*z) < eta
        assert 2+eta*width-(1-2*eta-F(2, cutoff))*cutoff < -110
        assert 6*1.783*cutoff/z < .1672
    assert 12*float(ratio)/(437*log(2)) < .4993
    assert 8*comb(12, 6)/4**6 < 2**.86 and 8*comb(14, 7)/4**7 < 2**.75
    assert 1+.962**20+2*.854**20 < 2**.65
    assert 2*sqrt(.84*HALF/(7*435)) > 302
    for colors, z, cap in ((0, 6_900_000, .0000159), (15, 138_000, .0008),
                            (435, 4700, .0233), (123, 16_800, .0065)):
        assert 2*z*max(6, 20*colors) <= HALF
        assert 6*float(ratio)*(1+2**-40)/(z*.693) < cap
    print("companion constants checked", float(ratio))


if __name__ == "__main__":
    rank_cost()
    carry_control()
    companion_checks()

