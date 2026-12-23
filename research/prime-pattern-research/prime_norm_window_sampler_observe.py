"""Adaptive observations on the eight-coefficient cubic prime sampler."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import ceil, gcd, lcm

from prime_norm_prefix import H
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_cubic import polynomial
from prime_norm_window_sampler_occupancy import BLOCKS
from quadratic_line_radius_strip_ternary_line import trial


LOG_LO = F(".69314718")
LOG_HI = F(".69314719")
GRH_BITS = 52_903_450
WRAP_BITS = (BLOCKS - 1).bit_length()
TF25_BITS = 48_574_161


def upward(x, digits=12):
    scale = 10**digits
    whole, fraction = divmod(ceil(x*scale), scale)
    return f"{whole}.{fraction:0{digits}}"


def support(bits, pivot, lower, inverse):
    """Log-price majorant, evaluated at the upper budget where x is positive."""
    x = F(bits - lower, pivot * 2**pivot)
    assert 0 <= x < 1
    return inverse * (1 + x + x*x/(2*(1-x/3)))


def physical():
    # Log(2) from 2*atanh(1/3), with the remaining terms bounded geometrically.
    partial = 2*sum(F(1, k*3**k) for k in range(1, 19, 2))
    assert LOG_LO < partial < partial + F(9, 4*19*3**19) < LOG_HI
    base = 2**(WHEEL_BITS + 1)
    # Existing bounds for the product of primes 5..2^25 and its wheel density.
    inverse25 = 1/F(".03239948080246")
    wheel = support(GRH_BITS, 25, 48_284_613 - base, inverse25)
    endpoint_bits = H//2 + 30
    assert START_BITS - GRH_BITS - endpoint_bits == 100
    # The extra factor four covers the omitted first point and K/(K-3).
    grh = wheel/((H-34)*LOG_LO) + F(1, 2**98)
    assert grh < F(".0000001352")
    print("GRH support, one slot, three slots, 3 x 2^20, 2^21, minimum menu")
    print(upward(wheel), upward(grh, 16), upward(3*grh, 16),
          upward(3*2**20*grh), upward(2**21*grh), ceil(1/(2*grh)))

    # log2 primorial(2^27) using the central binomial and excess prime powers.
    pivot = 27
    lower = 2**pivot - (pivot+1) - pivot*2**14 - base
    inverse27 = F("1.782") * (pivot*LOG_HI + 1/(2*pivot*LOG_LO))
    universal = support(START_BITS, pivot, lower, inverse27)
    print("unconditional support", upward(universal))
    print("bits left, one slot, three slots, minimum menu")
    for left in (START_BITS-GRH_BITS, 1_000_000, 10_000, 600, 593, 592):
        log_mean = left*LOG_LO - F(1, 10**12)
        assert log_mean > 10
        probability = 2*universal/log_mean
        print(left, upward(probability, 16), upward(3*probability), ceil(1/(2*probability)))
        assert (3*probability < F(1, 2)) == (left >= 593)

    for bits in (GRH_BITS, START_BITS-600):
        available = bits - WRAP_BITS
        print("budget, LCM bits, after TF25, 32-bit probes, 52-bit probes")
        print(bits, available, available-TF25_BITS, available//32, available//52)


def policy(size, shifts, first, high, advice):
    """The second modulus depends on a public strike pattern and a comparison."""
    hits = tuple((1 + 6*(size+first+shift)) % 5 == 0 for shift in shifts)
    return (5, 10, 11, 15, 25, 35)[(sum(hits) + 2*high + 3*advice) % 6]


def partitions(size, offsets, advice):
    """Symbolic transcript refinement by arithmetic progressions."""
    cuts = sorted({0, size, *(size-offset for offset in offsets)})
    for lo, hi in zip(cuts, cuts[1:]):
        shifts = tuple(offset - size*(lo+offset >= size) for offset in offsets)
        for first in range(5):
            pivot = size*(1+first)//6
            for high, (start, end) in enumerate(((lo, min(pivot, hi)), (max(lo, pivot), hi))):
                if start >= end:
                    continue
                second = policy(size, shifts, first, high, advice)
                step = lcm(5, second)
                origin = start + (first-start) % 5
                for base in range(origin, min(end, origin+step), 5):
                    key = shifts, first, high, base % second
                    yield key, range(base, end, step)


@cache
def totient(n):
    return sum(gcd(u, n) == 1 for u in range(n))


def small_support():
    # For the wheel 6 and pivot 8 the new primes cost a product of 35.
    # Round exp(log2(d/35)/24) down to 1+floor(log2(d/35))/24.
    wheel8 = F(totient(210), 210)
    for d in range(1, 401):
        power = d.bit_length() - (35).bit_length()
        if F(2)**power > F(d, 35):
            power -= 1
        assert F(2)**power <= F(d, 35) < F(2)**(power+1)
        assert wheel8*6*d/totient(6*d) <= 1 + F(power, 24)
    print("small support inequalities", 400)


def miniature():
    stats = Counter()
    for size in (61, 257, 1021):
        for a, b in (((0, 0, 0, 0), (0, 1, 1, 0)),
                     ((0, 7, 3, 11), (4, 5, 7, 1)),
                     ((0, size-1, 0, 0), (0, 0, 0, 0))):
            offsets = [polynomial(a, j) % size for j in range(4)]
            slopes = [polynomial(b, j) % size for j in range(4)]
            wins = [set(), set()]
            for advice in (0, 1):
                groups = defaultdict(list)
                for x in range(size):
                    actual = [polynomial((x, *a[1:]), j) % size for j in range(4)]
                    shifts = tuple(v-x for v in actual)
                    first = x % 5
                    high = x >= size*(1+first)//6
                    second = policy(size, shifts, first, high, advice)
                    strikes = sum((1+6*(size+v)) % 5 == 0 for v in actual)
                    index = (strikes + 2*high + 3*advice) % 6
                    assert second == (5, 10, 11, 15, 25, 35)[index]
                    groups[shifts, first, high, x % second].append(x)
                cells = list(partitions(size, offsets, advice))
                assert len(cells) == len(groups)
                assert sum(F(1, 2*cell.step) for _, cell in cells) <= len(set(offsets))
                assert len(cells) <= len(set(offsets))*2*55
                assert sum((len(cell)-1)*cell.step for _, cell in cells) <= size*len(cells)
                for key, cell in cells:
                    assert list(cell) == groups[key]
                    shifts, first, high, remainder = key
                    stats["cells"] += 1
                    stats["singletons"] += len(cell) == 1
                    stats["wraps"] += min(shifts) < 0
                    stats["overlap"] += policy(size, shifts, first, high, advice) % 5 == 0
                    for rank in range(3):
                        j = (first+rank+advice) % 4
                        i = (remainder+rank+high) % 4
                        step = 6*cell.step
                        base = 1+6*(size+cell.start+shifts[j]+i*slopes[j])
                        labels = [1+6*(size+(x+offsets[j]) % size+i*slopes[j]) for x in cell]
                        assert labels == [base+k*step for k in range(len(cell))]
                        hits = {x for x, label in zip(cell, labels) if trial(label)}
                        wins[advice].update(hits)
                        stats["labels"] += len(cell)
                        if gcd(base, step) != 1:
                            assert not hits
                            stats["nonunits"] += 1
                        elif len(cell) > 1:
                            # A stronger rational test with log n rounded up to whole bits.
                            log_hi = (len(cell)-1).bit_length()*LOG_HI
                            assert len(hits)*totient(step)*log_hi <= 2*len(cell)*step
                            stats["unit counts"] += 1
            best = sum(any(x in branch for branch in wins) for x in range(size))
            assert best == len(wins[0] | wins[1]) <= sum(map(len, wins))
            stats["advice gains"] += best > max(map(len, wins))
    assert all(stats.values())
    print("miniature", dict(stats))


if __name__ == "__main__":
    physical()
    small_support()
    miniature()
