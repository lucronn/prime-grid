"""Compare split wheel extensions by true hit cost and guaranteed tag capacity."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover import compressed_product
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through
from theta_decode import Field, powers

SCALE = 1 << 96
K = 166_490_646
CUTS = (16, 18, 20, 21, 22, 23)
ORDER = (1 << 24)+1
FLOOR = (503*SCALE+999)//1000


def up(n, d):
    return (n+d-1)//d


def ceiling(ratio):
    return up(SCALE*ratio.numerator, ratio.denominator)


@dataclass(frozen=True)
class Extension:
    count: int
    bits: int
    survival: int
    upper_price: int
    lower_price: int


def extensions(group):
    result = {}
    count = bits = 0
    lower = upper = survival = SCALE
    maximum = 1 << max(CUTS)
    small = primes_through(isqrt(maximum))
    for cut, previous in zip(CUTS, (16,)+CUTS):
        for residue in group:
            first = (1 << previous)+((residue-(1 << previous)) % 24)
            length = up((1 << cut)-first, 24)
            flags = bytearray([1])*length
            for p in small[2:]:
                start = -first*pow(24, -1, p) % p
                if start < length:
                    flags[start::p] = bytes(1+(length-1-start)//p)
            for index, present in enumerate(flags):
                if not present:
                    continue
                p = first+24*index
                count += 1
                bits += p.bit_length()
                survival = survival*(p-1)**2//(p*p)
                if p % 3 == 1:
                    num, den = p-1, p+1
                else:
                    num, den = (p+1)**2, p*p+1
                lower = lower*num//den
                upper = up(upper*num, den)
        result[cut] = Extension(count, bits, survival, upper, lower)
    return result


def base_survival():
    split = inert = SCALE
    for p in primes_through(65536)[2:]:
        if p % 8 in (1, 7):
            split = split*(p-1)**2//(p*p)
        elif p <= 1024:
            inert = inert*(p*p-1)//(p*p)
    return split, inert


def slice_limits(s):
    denominator = 2048
    q = 1 << s
    counts = [0]*256
    for i in range(512):
        lo, hi = q*(512+3*i), q*(515+3*i)
        inside = isqrt(max(0, 2*lo*lo-(q*denominator)**2))//denominator
        outside = 1+isqrt(min(hi*hi, 2*hi*hi-(q*denominator)**2//8)-1)//denominator
        counts[i % 256] += 2*up(2*(outside-inside), 3)
    return counts


def slice_counts(s):
    counts = slice_limits(s)
    return max(counts), F(sum(m*(m-1) for m in counts), 256)


def crossing(first, upper, pair, false, max_draws):
    """Fixed downward powers for the minimum at the largest admissible excess."""
    x = SCALE-upper+pair//2
    y = first-pair
    z = first-up(pair, 2)
    if y <= 0 or 2*first <= 3*pair:
        return None
    max_draws = min(max_draws, 2+((2*first-3*pair)*(SCALE-upper)-1)//(first*first))
    power = SCALE
    last = 0
    for n in range(2, max_draws+1):
        total = power*(n*z*x+n*(n-1)//2*y*y)//(SCALE*SCALE)
        lower = total-up(2*SCALE, 1000)-n*false
        if lower >= FLOOR:
            assert last < FLOOR and (n-2)*first**2 < (2*first-3*pair)*(SCALE-upper)
            return n, F(lower, SCALE), F(last, SCALE)
        power = power*x//SCALE
        last = lower
    return None


@dataclass(frozen=True)
class Plan:
    cuts: tuple
    s: int
    wheel_count: int
    wheel_bits_upper: int
    draws: int
    slots: int
    floor: F
    preceding: F
    hits: F
    occupied: F
    coins: int


@dataclass(frozen=True)
class Moments:
    cuts: tuple
    s: int
    wheel_count: int
    wheel_bits_upper: int
    maximum: int
    first: int
    top: int
    pair: int
    false: int


def wheel_moments(exponents):
    both = extensions((1, 7))
    other = extensions((17, 23))
    split0, inert = base_survival()
    sizes = {s: slice_counts(s) for s in exponents}
    for cut_a, a in both.items():
        for cut_b, b in other.items():
            count = 3352+a.count+b.count
            bits = 47693+a.bits+b.bits
            assert count < 1_000_000 and bits < 10_000_000
            level = min(51_900_000, 51_950_000-bits)
            area = 110_000_000-2*bits-36
            omega = 2**19+(110_000_002)//20
            assert 2*level+575*27+26+omega-area < -35_000
            scale = split0*a.survival*b.survival//SCALE**2
            density = scale*inert//SCALE
            assert density > SCALE//8
            lower = F(density, SCALE)
            upper = F(density+count+8, SCALE)
            gamma = F(6232*6931, 2*10**8)
            sieve = F(1197660572, 10**9)*F(65537, 65536)*F(SCALE, scale)/(gamma*(level-40))
            for s, (maximum, pairs) in sizes.items():
                size = F(7*(2 << s), 4)
                first = int((1-F(1, 1 << 256))*size*SCALE/(upper*2*K*F(693147181, 10**9)))
                top = ceiling((1+F(1, 1 << 256))*size/(lower*(2*K-5)*F(693147180, 10**9)))
                pair = ceiling(2*sieve*sieve*pairs+F(1, 1 << 256))
                false = ceiling(size*F(6745555, 10**11)/(lower*(2*K-325)*F(693147180, 10**9))
                                +F(1, 1 << 95))
                law = Moments((cut_a, cut_b), s, count, bits, maximum, first, top, pair, false)
                yield law, a, b


def compare():
    trials = []
    exponents = range(10, 15)
    for law, a, b in wheel_moments(exponents):
        answer = crossing(law.first, law.top, law.pair, law.false, min(16_384, ORDER//law.maximum))
        if answer is None:
            continue
        n, floor, previous = answer
        factor = F(n, 1 << (14-law.s))
        hits = factor*F(15877793849, 10**6)*F(a.upper_price*b.upper_price, SCALE**2)
        occupied = factor*F(5244096, 10**6)*F(b.upper_price, SCALE)
        coins = n*(2*K-111490646-law.s-3+128)
        trials.append(Plan(law.cuts, law.s, law.wheel_count, law.wheel_bits_upper, n, n*law.maximum,
                           floor, previous, hits, occupied, coins))
    print("Passing", len(trials))
    metrics = {"hits": lambda p: p.hits, "occupied": lambda p: p.occupied,
               "draws": lambda p: p.draws, "slots": lambda p: p.slots}
    for label, metric in metrics.items():
        best = min(trials, key=lambda p: (metric(p), p.hits, p.wheel_bits_upper))
        print(label, best.cuts, best.s, best.wheel_count, best.wheel_bits_upper,
              best.draws, best.slots, float(best.floor), float(best.preceding),
              float(best.hits), float(best.occupied), best.coins)
    for s in exponents:
        group = [p for p in trials if p.s == s]
        if group:
            best = min(group, key=metrics["hits"])
            print("Width winner", s, best.cuts, best.draws, float(best.hits), float(best.occupied))
    for cuts in ((16, 16), (23, 16), (16, 23), (23, 23)):
        options = [p for p in trials if p.cuts == cuts]
        if options:
            best = min(options, key=metrics["hits"])
            print("Corner", cuts, best.s, best.draws, float(best.hits), float(best.occupied))


def tags_control(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride = size//q
    starts = list(grids(size, q, d, wheel))
    field = Field(8)
    tags = powers(field, field.generator(85), 85)
    product = compressed_product(4, 3, size*size//8)
    stats = Counter()
    for i in range(0, len(starts), 2):
        rank = raw = expected = correct = old = wrong = 0
        for x0, y0 in starts[i:i+2]:
            for y in (y0, y0+3*size//8):
                for base in (x0-size, x0):
                    active = []
                    for j in range(q):
                        x = base+stride*j
                        n = 2*y*y-x*x
                        if not (abs(x) < y and size*size//8 <= n < size*size):
                            continue
                        raw += 1
                        if x % 3:
                            divisors = 1
                            for _, e in factors(n):
                                divisors *= e+1
                            if divisors//2 % 2:
                                expected ^= tags[rank+len(active)]
                                old ^= tags[raw-1]
                            active.append(j)
                    if not active:
                        continue
                    for j in active:
                        m = (2*y*y-(base+stride*j)**2-7)//24
                        if product[m]:
                            gap = j-active[0]
                            advance = 2*(gap//3) + int(gap % 3 != 0)
                            correct ^= tags[rank+advance]
                            wrong ^= tags[rank+gap]
                    rank += len(active)
        assert expected == correct
        stats["words"] += 1
        stats["wrong advance"] += wrong != correct
        stats["raw ranks"] += old != correct
    print("Tags", (wheel, k, d, s), dict(stats))
    assert stats["wrong advance"] and stats["raw ranks"]


if __name__ == "__main__":
    compare()
    for params in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        tags_control(*params)
