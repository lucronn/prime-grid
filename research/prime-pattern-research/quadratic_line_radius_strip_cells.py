"""Integer certificates for a start-residue and wrap-pattern selector."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import compress, islice
from math import gcd, isqrt, prod


SCALE = 10**24
BITS = 82_292_758
LOG_LOW = F(".693147180559945309417232")
LOG_HIGH = LOG_LOW+F(1, SCALE)
ELL = sum(F(1, (2*j+1)*2**(j+1)) for j in range(100))
FULL_CAPS = {24: F("1.217942330e-6"), 25: F("1.533038288e-6")}


def split_blocks(start, stop):
    """Prime candidates in two progressions, with no list of all primes."""
    for residue in (1, 7):
        first = start+1+(residue-start-1) % 8
        size = (stop-first)//8+1
        live = bytearray([1])*size
        if first == 1:
            live[0] = 0
        for p in range(3, isqrt(stop)+1, 2):
            begin = max(0, (p*p-first+7)//8)
            begin += (-first*pow(8, -1, p)-begin) % p
            if begin < size:
                live[begin::p] = bytes(1+(size-1-begin)//p)
        values = compress(range(first, stop+1, 8), live)
        while block := tuple(islice(values, 48)):
            yield block


def shift_product(bounds, factor):
    lo, hi, bits = bounds
    low, high = lo*factor, hi*factor
    shift = max(0, low.bit_length()-96)
    return low >> shift, -((-high) >> shift), bits+shift


def bit_count(bounds):
    lo, hi, bits = bounds
    assert lo.bit_length() == hi.bit_length()
    return bits+lo.bit_length()


def wheels():
    total, extra = (1, 1, 0), (1, 1, 0)
    odds = survival = SCALE
    count = 0
    start = 0
    for height in (20, 24, 25):
        for block in split_blocks(start, 2**height):
            factor = prod(block)
            total = shift_product(total, factor)
            count += len(block)
            numerator = prod(p+1 for p in block)
            denominator = prod(p-1 for p in block)
            odds = (odds*numerator+denominator-1)//denominator
            if height > 20:
                extra = shift_product(extra, factor)
                survival = survival*prod(p-2 for p in block)//factor
        start = 2**height
        size = bit_count(total)
        if height == 20:
            assert count == 41_003 and size == 755_450
            continue
        if height == 25:
            assert count == 1_031_727 and size == 24_199_214
        loss = F(".00003714")/(1-F(1, 2**25))
        # exp(loss) <= 1 + loss + loss^2/(2(1-loss)).
        deleted = F("1.233700550136170")*F(odds, SCALE)*(1+loss+loss**2/(2*(1-loss)))
        print("Cutoff, split count, full and extra bits, deletion upper, survival lower",
              height, count, size, bit_count(extra), float(deleted), float(F(survival, SCALE)))
        yield height, size, bit_count(extra), deleted


def optimum(length_bits, deleted):
    def bound(level):
        main = deleted/(ELL*level*LOG_LOW/2-1)
        endpoint = (1+level*LOG_HIGH)**2/2**(length_bits-2*level)
        return main+endpoint

    # Strict convexity and endpoint dominance at the broad bracket.
    center = length_bits//2
    lo, hi = center-100, center
    assert bound(lo) > bound(lo+1) and bound(hi) > bound(hi-1)
    while lo < hi:
        mid = (lo+hi)//2
        if bound(mid) < bound(mid+1):
            hi = mid
        else:
            lo = mid+1
    assert bound(lo-1) >= bound(lo) <= bound(lo+1)
    return lo, bound(lo)


def production():
    v = F(1, 3)
    log = 2*sum(v**(2*j+1)/(2*j+1) for j in range(32))
    assert LOG_LOW < log < log+2*v**65/(65*(1-v*v)) < LOG_HIGH
    assert F("3.141592653589793239")**2/8 < F("1.233700550136170")
    for height, full, extra, deleted in wheels():
        for bits in (full, extra):
            available = BITS-bits-23
            for margin in (0, 100):
                level, cap = optimum(available-margin, deleted)
                rounded = -((-cap*10**15)//1)
                assert cap < F("1.6e-6")
                print("B, bits, margin, level, cap × 10^15 rounded up",
                      height, bits, margin, level, rounded)
        _, uniform = optimum(BITS-full-23-100, deleted)
        assert uniform < FULL_CAPS[height]


def probe_prices():
    widths = (2**20, 2**21, 2**22)
    rare = F(1, 2**100)
    error = F(".00641966")
    rate = F(".87")/2**23*(1-F(1, 2**27))-rare
    k, square = 83_048_208, F(".0066899224")
    for height, cap in FULL_CAPS.items():
        fixed = (F(1, 2)-3*rare)/cap
        expected = (F(1, 2)-cap-3*rare)/(2*cap)
        print("Full cutoff, 50% list cap needed, one-output expected reads, ten-guess ceiling",
              height, int(fixed)+1, float(expected), float(10*cap+3*rare))
        floors = []
        for n in widths:
            good = n*rate-n*(n-1)//2*rate**2
            wanted = good-error-cap-rare
            floors.append(wanted/(2*cap))
            print("Width, necessary zero-path cap, expected reads",
                  n, int(wanted/cap)+1, float(floors[-1]))
        aggregate = sum(floors)
        any_error = aggregate-3*error/cap
        print("Expected reads for total error or union budget", float(aggregate), float(any_error))
        for doubling in (0, F(".001"), square):
            path = (4*k-1)*square+2*k*doubling
            spare = 290*86400-2*path-F(sum(widths), 1000)
            print("Seconds per read, direct T4-years from expected reads", float(spare/aggregate),
                  float((aggregate*path+2*path+75*86400+F(sum(widths), 1000))/(365*86400)))


def toy():
    stats = Counter()
    for q in (29, 35, 53):
        for stride in range(q):
            starts = defaultdict(list)
            for a in range(q):
                wraps = tuple(((a+stride*j)//q, (a+stride*j+(q+1)//2)//q) for j in range(8))
                starts[wraps].append(a)
            assert len(starts) <= 16
            for interval in starts.values():
                assert interval[-1]-interval[0]+1 == len(interval)
            for period in (1, 7, 17):
                small = 0
                for wraps, interval in starts.items():
                    for offset in range(min(len(interval), period)):
                        cells = interval[offset::period]
                        assert cells == list(range(cells[0], cells[-1]+1, period))
                        size = len(cells)
                        stats["cells"] += 1
                        if size == 1:
                            small += 1
                            stats["singletons"] += 1
                        for j in range(8):
                            first = 1+2*(cells[0]+stride*j-q*wraps[j][1])
                            labels = [(511**2-512*(first+2*period*t)**2) for t in range(size)]
                            for a, label in zip(cells, labels):
                                y = (1+2*(a+stride*j)+q) % (2*q)-q
                                assert label == 511**2-512*y*y
                            check_sieve(period, first, labels, stats)
                assert small <= 16*period
    assert stats["merged"] and stats["mean failed"] and stats["prime singleton"]
    print("Toy cells", dict(stats))


@cache
def is_prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


@cache
def local_sieve(period, first):
    weights = {}
    mass = F(1)
    roots = 1
    for p in (7, 17, 23):
        if gcd(period, p) > 1:
            continue
        count = sum((511**2-512*(first+2*period*j)**2) % p == 0 for j in range(p))
        assert count == (1 if p == 7 else 2)
        mass += F(count, p-count)
        weights[p] = F(-p, p-count)
        roots += count
    return mass, {p: weight/mass for p, weight in weights.items()}, roots


@cache
def verify_interval(period, first, labels):
    mass, weights, roots = local_sieve(period, first)
    total = F()
    for label in labels:
        prime = is_prime(label)
        majorant = (1+sum(weight for p, weight in weights.items() if label % p == 0))**2
        assert majorant >= prime
        total += majorant
    assert abs(total-len(labels)/mass) <= roots**2
    return len(labels) == 1 and is_prime(labels[0]), 7 in weights, total > len(labels)/mass


def check_sieve(period, first, labels, stats):
    prime, merged, failed = verify_interval(period, first, tuple(labels))
    stats["prime singleton"] += prime
    stats["merged"] += merged
    stats["mean failed"] += failed
    stats["selected-cell checks"] += 1


if __name__ == "__main__":
    production()
    probe_prices()
    toy()
