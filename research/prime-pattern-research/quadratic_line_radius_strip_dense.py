"""Finite bounds for independent windows on a fixed dense prime population."""

from fractions import Fraction as F
from math import ceil, gcd, prod

from cf_sieve import prime_quotients
from probe import EULER, HI, LO
from structure import primes_through


SLOTS = 2**23
START_BITS = 119_000_128
LOG_HEIGHT = 110_730_920
LOG_LEVEL = 55_000_000
PAIR = F(133, 10**14)
EDGE = F(1, 2**120)
DEBIT = F(1, 10**7) + F(1, 2**104)
SCALE = 2**96


def log_bounds(n):
    x = F(n-1, n+1)
    estimate = 2*sum(x**k/k for k in range(1, 51, 2))
    return estimate, estimate+2*x**51/(51*(1-x*x))


def wheel_bounds():
    low2, high2 = log_bounds(2)
    low3, high3 = log_bounds(3)
    assert LO < low2 < high2 < HI
    assert 166_096_405 < 104_795_164*low3/high2
    assert 104_795_164*high3/low2 < 166_096_406
    counts, _ = prime_quotients(25)
    for bits in (24, 25):
        count = counts[2**bits]-2
        upper = sum(j*(counts[2**j]-counts[2**(j-1)]) for j in range(3, bits+1))
        lower = upper-count
        print("Wheel depth, prime count, bit-log endpoints", bits, count, lower, upper)
        if bits == 24:
            assert 6*upper < 166_096_405
        else:
            assert 166_096_405-upper-5 > LOG_HEIGHT
            assert 166_096_406-lower < START_BITS-128
    assert 2*166_096_405 > 3*(LOG_HEIGHT+8)
    assert 2*166_096_406 < 3*(START_BITS-128)
    assert len(primes_through(4096)[2:]) >= 256


def sieve_bounds():
    inverse = EULER*25*HI*(1+1/(2*(25*LO)**2))
    assert inverse < 31
    assert (1+LOG_LEVEL)**2 < 2**54
    assert 2*LOG_LEVEL+54+120 < LOG_HEIGHT-1
    assert LOG_HEIGHT-1 > 134 and F(8192, 2**134) < EDGE
    single = 31/(LOG_LEVEL*LO)+EDGE
    pair = 2*(31/(LOG_LEVEL*LO))**2+EDGE
    assert 8192*single < F(1, 2) and pair < PAIR
    # Each s in the small-square range gives one reduced progression.
    residues = sum(gcd(r, 210) == 1 for r in range(210))
    assert residues == 48
    tail = residues*(F(1, 210*2**24)+F(1, 2**48))
    small = 62*(1+EDGE)*tail/((LOG_HEIGHT-120)*LO)
    large = F(2*145**3, 2**136)+EDGE
    assert large < F(1, 2**112)
    false = SLOTS*(small+F(1, 2**59)+large)*(1+EDGE)
    assert false < F(93, 10**9)
    print("Single, pair, false cap", float(single), float(pair), float(false))


def denominators():
    tests = 0
    for cutoff in (3, 7, 11):
        primes = primes_through(128)
        inverse = prod(F(p, p-1) for p in primes if p <= cutoff)
        weights = {1: F(1)}
        for p in primes:
            if p > cutoff:
                weights.update({p*d: g*F(2, p-2) for d, g in weights.items()
                                if p*d <= 128})
        harmonic = total = F(0)
        for level in range(1, 129):
            divisors = sum(level % i == 0 for i in range(1, level+1))
            harmonic += F(divisors, level)
            total += weights.get(level, 0)
            assert harmonic <= inverse**2*total
            tests += 1
    print("Exact two-root denominator checks", tests)


def floor_interval(mean, bits, stages):
    """Bracket the conservative certificate by outward-rounded squaring."""
    width = 2**bits
    assert 1 <= stages <= 23-bits
    lower = width*(mean/SLOTS-EDGE) - width*(width-1)*PAIR
    assert 0 < lower < F(1, 2)
    base = SCALE*(1-2*lower)
    lo, hi = int(base), ceil(base)
    miss_lo = miss_hi = F(1)
    for exponent in range(23-bits):
        if exponent >= 23-bits-stages:
            miss_lo *= F(SCALE+lo, 2*SCALE)
            miss_hi *= F(SCALE+hi, 2*SCALE)
        lo = lo*lo//SCALE
        hi = (hi*hi+SCALE-1)//SCALE
    return 1-miss_hi-DEBIT, 1-miss_lo-DEBIT


def schedule(bits, stages):
    low, high = 750_000, 1_000_000
    while high-low > 1:
        mid = (low+high)//2
        cert, _ = floor_interval(F(mid, 10**6), bits, stages)
        if cert >= F(1, 2):
            high = mid
        else:
            low = mid
    assert floor_interval(F(low, 10**6), bits, stages)[1] < F(1, 2)
    assert floor_interval(F(high, 10**6), bits, stages)[0] >= F(1, 2)
    lower, upper = floor_interval(F(87, 100), bits, stages)
    assert upper-lower < F(1, 10**18)
    slots = SLOTS-(SLOTS >> stages)
    starts = slots >> bits
    visits = (SLOTS >> bits)-1+bits
    print("Width, stages, floor, threshold in millionths, slots, starts, bytes, visits",
          2**bits, stages, round(float(lower), 12), (low, high), slots, starts,
          starts*(START_BITS//8), visits)
    return lower


def windows():
    width, length = 4, 10
    starts = length-width+1
    masks = [((1 << width)-1) << a for a in range(starts)]
    blind = pairs = descents = 0
    for support in range(1 << length):
        counts = [(support & mask).bit_count() for mask in masks]
        odd = sum(k % 2 for k in counts)
        blind += int(support != 0 and odd == 0)
        assert odd >= sum(k-k*(k-1) for k in counts)
        assert length*sum(counts) >= width*(starts*support.bit_count()-length*(width-1))
        observed = 0
        for a, left in enumerate(masks):
            for b, right in enumerate(masks):
                parity = (support & (left ^ right)).bit_count() % 2
                assert parity == (counts[a]+counts[b]) % 2
                pairs += 1
                observed += parity
                if parity:
                    pos = a if counts[a] % 2 else b
                    for half in (2, 1):
                        first = ((1 << half)-1) << pos
                        if (support & first).bit_count() % 2 == 0:
                            pos += half
                    assert support & (1 << pos)
                    descents += 1
        assert observed == 2*odd*(starts-odd)
    assert blind
    print("Paired starts, odd descents, blind nonempty supports", pairs, descents, blind)


if __name__ == "__main__":
    wheel_bounds()
    sieve_bounds()
    denominators()
    windows()
    for nbits, groups in ((0, 23), (12, 6), (12, 7), (12, 11), (13, 10)):
        chance = schedule(nbits, groups)
        assert (chance > F(1, 2)) == (nbits != 13)
