"""Small exact controls for single-bit affine charts on the rotated norm window."""

from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random
from time import process_time


def top(word, period):
    return 2*(word % period)//period


def complete_cycles(stats):
    # The input has already been relabelled by the affine comparison word.
    for bits in range(3, 7):
        size = 1 << bits
        half = size//2
        for a, b, c in product(range(0, size, 2), range(1, size, 2), range(half)):
            stats["complete comparisons"] += 1
            if any((a*x*x+b*x+c) % size >= half for x in range(half)):
                continue
            row = [(a*x*x+b*x+c) % size for x in range(size)]
            if b % 4 == 3:
                row = [(half-1-y) % size for y in row]
            assert row == list(range(size)) or row == [x ^ 1 for x in range(size)]
            if bits >= 4:
                assert 2*a % size == 0
            elif 2*a % size:
                stats["three-bit exceptions"] += 1
    assert stats["three-bit exceptions"]


def short_periods(stats):
    rng = Random(41093)
    for size in (32, 64, 128, 256):
        for _ in range(128):
            q = rng.choice((4, 8, 16))
            a = (size//q)*rng.randrange(1, q, 2)
            b, c = rng.randrange(1, size, 2), rng.randrange(size)
            target = [top(a*x*x+b*x+c, size) for x in range(size)]
            den = rng.randrange(2, 4*size)
            slope, base = rng.randrange(-den, den), rng.randrange(den)
            nearest = (2*size*slope+den)//(2*den)
            shift = size*slope-nearest*den
            reduced = 0
            for x, truth in enumerate(target):
                first = top(slope*x+base, den)
                second = top(slope*(x+size)+base, den)
                rounded = top(nearest*den*x+(base+shift)*size, den*size)
                if first == second:
                    assert first == rounded
                reduced += rounded != truth
            if nearest % 2:
                inverse = pow(nearest, -1, size)
                step_changes = sum(target[x] != target[(x+inverse) % size]
                                   for x in range(size))
                assert 2*step_changes >= size-4*q
                assert 4*reduced >= size-4*q-4
            else:
                assert 2*reduced == size
            stats["two-period comparisons"] += 1


def drift_checks(stats):
    for den in range(2, 65):
        for delta in range(1, den//2+1):
            r = den//(2*delta)
            for start in range(den):
                ones = sum(top(start+j*delta, den) for j in range(2*r+1))
                assert r <= ones <= r+1
                stats["drift blocks"] += 1
    rng = Random(611)
    for _ in range(256):
        size = rng.choice((8, 16, 32))
        den = rng.randrange(3, 100)
        delta = rng.randrange(-(den//2), den//2+1)
        periods = rng.randrange(2, 32)
        for y in range(size):
            phase = rng.randrange(den*size)
            changes = 0
            for i in range(periods):
                rounded = phase+i*delta*size
                changes += top(rounded, den*size) != top(rounded+delta*y, den*size)
            assert changes*den <= 2*periods*abs(delta)+2*den
            stats["drift crossings"] += 1


def complete_sums(stats):
    # Check squared magnitudes symbolically in Z[X]/(X^(q/2)+1).
    for q in (4, 8, 16, 32):
        for a, b in product(range(1, q, 2), range(q)):
            phases = [(a*x*x+b*x) % q for x in range(q)]
            counts = Counter((x-y) % q for x in phases for y in phases)
            assert counts[0]-counts[q//2] in (0, 2*q)
            assert all(counts[j] == counts[j+q//2] for j in range(1, q//2))
            stats["quadratic sums"] += 1


def lifts(stats):
    for bits in (4, 6, 8, 10):
        size = 1 << bits
        step = 1 << (bits//2-1)
        for a, b in ((36, 21), (2, 1)):
            for scale, start in ((1, 0), (-3, 7), (25, -31)):
                def value(x):
                    return (start+scale*(a*x*x+b*x)) % size

                assert len({value(x) for x in range(size)}) == size
                for low in range(step):
                    offset = value(low)
                    slope = value(low+step)-offset
                    derivative = scale*step*(2*a*low+b)
                    for y in range(size//step):
                        actual = value(low+step*y)
                        assert (offset+slope*y) % size == actual
                        stats["lifted values"] += 1
                        stats["wrong derivative"] += top(offset+derivative*y, size) != top(actual, size)
                # A full-word equality mask is one class, regardless of the chart bound.
                assert sum(value(x) == 0 for x in range(size)) == 1
                if a == 36:
                    stride = step//2
                    for low in range(stride):
                        slope = scale*stride*(2*a*low+b)
                        errors = sum(top(value(low+stride*y), size) !=
                                     top(value(low)+slope*y, size)
                                     for y in range(size//stride))
                        assert 4*errors == size//stride
                        stats["quarter-error charts"] += 1
        # The two factors of an individual section have complementary sizes.
        if bits <= 6:
            left = [(36*x*x+21*x) % size for x in range(size)]
            right = [(-2*x*x-x) % size for x in range(size)]
            for j in range(size):
                nx = sum(x & ~j == 0 for x in left)
                ny = sum(y & j == j for y in right)
                assert nx == 1 << j.bit_count() and nx*ny == size
                stats["mixed masks"] += 1
    assert stats["wrong derivative"]


def physical_constants():
    # Work only with exponents. The Fourier and chart margins below are strict.
    b = 110730962
    m = b//2
    length_bits = 116980300
    assert 166096404-49116055-10 > length_bits
    assert 2*(b+1) < 2**28 and 2*(5+2*length_bits) < 2**29
    assert b+1 < 2**27 and 2**(58-80)+2**(58+27-100) < 2**-14
    cap_bits = length_bits-(m-1)
    assert m+100 < cap_bits
    for valuation in (1, 2):
        assert b-valuation-2*(m-2) >= 2
        assert b-valuation-2*(m-81) >= 160
    assert m-80 > 200 and cap_bits-(m+80) > 210
    threshold = Fraction(1, 4)-Fraction(1, 2**96)
    assert (1-Fraction(1, 2**210))*(Fraction(1, 4)-Fraction(1, 2**98)) > threshold
    assert (1-Fraction(1, 2**108))/3 > threshold
    print("chart count exponent", m-1)


if __name__ == "__main__":
    started = process_time()
    totals = Counter()
    complete_cycles(totals)
    short_periods(totals)
    drift_checks(totals)
    complete_sums(totals)
    lifts(totals)
    physical_constants()
    print(dict(totals), "CPU", round(process_time()-started, 6))
