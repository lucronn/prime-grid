"""Short square tests for x^2 + c y^2 = A + R d on a wheel strip."""
from collections import Counter
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_reciprocal_flat import SAVED_Y, T
from grid_strip_holdout import small_primes


COEFFICIENTS = (4, 2, -2)
TWOS = 1 << 13
REVERSE = bytes(int(f"{i:08b}"[::-1], 2) for i in range(256))


def primes_after(cutoff, count):
    values = []
    p = (cutoff+1) | 1
    while len(values) < count:
        if fmpz(p).is_prime():
            values.append(p)
        p += 2
    return values


def bit_slice(data, offset, count):
    """Read only the bytes containing the requested bits, low bit first."""
    first = offset//8
    last = (offset+count+7)//8
    value = int.from_bytes(data[first:last], "little") >> (offset % 8)
    return value & ((1 << count)-1)


def reverse_bits(value, count):
    size = (count+7)//8
    transformed = value.to_bytes(size, "little").translate(REVERSE)
    return int.from_bytes(transformed, "big") >> (8*size-count)


class SquareWindow:
    """Bits for residues from zero through floor(p/2), built once per prime."""

    def __init__(self, prime):
        self.p = prime
        self.middle = prime//2
        assert prime > T and fmpz(prime).is_prime()
        self.data = np.zeros((self.middle+8)//8, dtype=np.uint8)
        block = 1 << 18
        for first in range(0, self.middle+1, block):
            x = np.arange(first, min(first+block, self.middle+1), dtype=np.uint64)
            residues = x*x % prime
            keep = residues[residues <= self.middle].astype(np.int32)
            np.bitwise_or.at(self.data, keep//8, (1 << (keep % 8)).astype(np.uint8))
        self.data = memoryview(self.data)

    def window(self, start, negative, width=T):
        """Allow one Legendre sign plus zero, even across midpoint and wrap."""
        zero = (-start) % self.p
        value = 0
        offset = 0
        while offset < width:
            if start <= self.middle:
                count = min(width-offset, self.middle+1-start)
                segment = bit_slice(self.data, start, count)
            else:
                count = min(width-offset, self.p-start)
                segment = bit_slice(self.data, self.p-start-count+1, count)
                segment = reverse_bits(segment, count)
                if self.p % 4 == 3:
                    segment ^= (1 << count)-1
            value |= segment << offset
            start = (start+count) % self.p
            offset += count
        if negative:
            value ^= (1 << width)-1
            if zero < width:
                value |= 1 << zero
        return value


def ranges(a, stride, x, square, c):
    """Positive y, with the restricted Gaussian axis and negative cone."""
    if c > 0:
        minimum = 0 if c == 4 and x % 4 == 3 else c
        return max(1, (square+minimum-a+stride-1)//stride), T
    low = (square-2*a)//(2*stride)+1
    high = (square-a-2)//stride
    return max(1, low), min(T, high)


def lifted_mask(count, value, step, g):
    """Force g^2 to divide value + step*j at every zero-tag prime."""
    if g == 1:
        return (1 << count)-1
    first = (-value//g)*pow(step//g, -1, g) % g
    if first >= count:
        return 0
    if first+g >= count:
        return 1 << first
    length = (count-1-first)//g+1
    bits = ((1 << (g*length))-1)//((1 << g)-1)
    return bits << first


class Filters:
    def __init__(self, stride, tables):
        assert stride % 4 == 2 and TWOS >= T
        self.stride = stride
        self.odd = stride//2
        self.inverse = pow(self.odd, -1, TWOS)
        bits = 0
        for y in range(TWOS//2+1):
            bits |= 1 << (self.inverse*y*y % TWOS)
        self.twos = bits | (bits << TWOS)
        self.rules = {}
        for c in COEFFICIENTS:
            jump = 2 if c == 4 else 8
            step = jump*stride//c
            rules = []
            for table in tables:
                p = table.p
                inv = pow(step, -1, p)
                negative = pow(step, (p-1)//2, p) == p-1
                rules.append((table, inv, negative))
            self.rules[c] = jump, step, rules

    def solve(self, a, x, c, depths):
        square = x*x
        low, high = ranges(a, self.stride, x, square, c)
        jump, step, rules = self.rules[c]
        difference = (a-square)//2
        wanted = 0 if c == 4 else c//2
        first = low+((wanted-difference)*self.inverse-low) % jump
        if first > high:
            return []
        count = (high-first)//jump+1
        value = (difference+self.odd*first)//(c//2)
        depths[-2] += count
        g = gcd(self.odd, difference)
        mask = lifted_mask(count, value, step, g)
        depths[-1] += mask.bit_count()
        if c == 4:
            mask &= self.twos >> ((value*self.inverse) % TWOS)
        depths[0] += mask.bit_count()
        for i, (table, inv, negative) in enumerate(rules, 1):
            if not mask:
                break
            start = (value*inv) % table.p
            mask &= table.window(start, negative, count)
            depths[i] += mask.bit_count()
        hits = []
        while mask:
            bit = mask & -mask
            j = bit.bit_length()-1
            mask ^= bit
            square = value+step*j
            y = isqrt(square)
            if y*y == square:
                hits.append(first+jump*j)
        return hits


def direct(a, x, c, stride, native=False):
    """Use the same short column class and test each square without odd masks."""
    square = x*x
    low, high = ranges(a, stride, x, square, c)
    if c == 4:
        inc = 2
        if (a-square+low*stride) % 4:
            low += 1
    else:
        inc = 8
        while (a-square+low*stride-c) % 16:
            low += 1
    value = (a-square+low*stride)//c
    step = stride*inc//c
    if native:
        value = fmpz(value)
        step = fmpz(step)
    hits = []
    for d in range(low, high+1, inc):
        if native:
            hit = value.is_square()
        else:
            y = isqrt(value)
            hit = y*y == value
        if hit:
            hits.append(d)
        value += step
    return hits


def window_check(table):
    p = table.p
    checked = 0
    for start in (0, 1, table.middle-T//2, table.middle, table.middle+1, p-T, p-T//2, p-1):
        for negative in (False, True):
            window = table.window(start, negative)
            for i in range(T):
                symbol = pow((start+i) % p, (p-1)//2, p)
                expected = symbol == 0 or (symbol == p-1) == negative
                assert ((window >> i) & 1) == expected
                checked += 1
    return checked


def axis_check(tables):
    """Ensure both signs of the square-root character are exercised."""
    filters = Filters(30, tables)
    kept = skipped = 0
    for x in range(7, 301, 2):
        if gcd(x, 30) != 1:
            continue
        d, a = divmod(x*x, 30)
        hits = filters.solve(a, x, 4, Counter())
        assert (d in hits) == (x % 4 == 3)
        kept += d in hits
        skipped += d not in hits
    assert kept and skipped
    print("Axis included and omitted", kept, skipped)


def reduced_strip():
    wheel, q = 210, 29*31
    stride = wheel*q
    a = 1+q*8
    assert gcd(a, wheel) == 1
    cases = []
    for c in COEFFICIENTS:
        upper = isqrt((2 if c < 0 else 1)*(a+stride*T))
        roots = set(range(1, upper+1, 2))
        for p in (3, 5, 7, 29, 31):
            inverse = pow(c, -1, p)
            allowed = {x for x in range(p)
                       if pow((a-x*x)*inverse, (p-1)//2, p) != p-1}
            roots = {x for x in roots if x % p in allowed}
        cases.extend((a, x, c) for x in sorted(roots))
    return stride, cases


def large_cases():
    wheel = prod(small_primes(T))
    q = 5003
    stride = wheel*q
    rng = Random(92387)
    cases = []
    radius = isqrt(stride*T)
    for c in COEFFICIENTS:
        rx, ry = next((x, y) for y in range(1, 20) for x in range(1, q)
                      if (x*x+c*y*y) % q == 1)
        for positive in (False, True):
            while True:
                x = rng.randrange(radius//2, 3*radius//4)
                x += (rx-x) % q
                if x % 2 == 0:
                    x += q
                y = rng.randrange(radius//8, radius//5) if positive else rng.randrange(stride)
                y += (ry-y) % q
                if y % 2 == 0:
                    y += q
                a = (x*x+c*y*y) % stride
                if gcd(a, wheel) == 1 and gcd(y, stride//2) == 1:
                    break
            assert a % q == 1 and gcd(stride//2, (a-x*x)//2) == 1
            if positive:
                d = (x*x+c*y*y-a)//stride
                assert 1 <= d <= T and x > 2*y
            cases.append((a, x, c))
    return stride, cases


def benchmark(stride, cases, tables, check=False):
    filters = Filters(stride, tables)
    depths = Counter()
    starts = process_time()
    reads = [filters.solve(a, x, c, depths) for a, x, c in cases]
    elapsed = process_time()-starts
    times = []
    for native in (False, True):
        starts = process_time()
        expected = [direct(a, x, c, stride, native) for a, x, c in cases]
        times.append(process_time()-starts)
        assert expected == reads
    print("Stride bits, x inputs, hits, exact calls", stride.bit_length(), len(cases),
          sum(map(len, reads)), depths[len(tables)])
    print("Columns after residue class and zero lift", depths[-2], depths[-1])
    print("Total columns left by mask depth", [depths[i] for i in range(len(tables)+1)])
    print("CPU ms for masks, Python isqrt, FLINT is_square", *(1000*t for t in [elapsed]+times))
    if check:
        assert (len(cases), sum(map(len, reads)), depths[len(tables)]) == (2908, 4811, 4889)
        a = cases[0][0]
        marks = Counter(d for hits in reads for d in hits)
        for d in range(1, T+1):
            n = fmpz(a+stride*d)
            assert marks[d] % 2 == int(n.divisor_sigma(0))//2 % 2
        print("Independent divisor checks", T)


def main():
    assert T == 5000
    starts = process_time()
    tables = [SquareWindow(p) for p in primes_after(5003, 12)]
    print("Build cost in CPU ms", 1000*(process_time()-starts))
    print("Small-period sign and wrap checks", sum(window_check(t) for t in tables[:2]))
    axis_check(tables)
    benchmark(*reduced_strip(), tables, check=True)
    benchmark(*large_cases(), tables)
    primes = primes_after(SAVED_Y, 12)
    starts = process_time()
    table = SquareWindow(primes[0])
    print("One real prime, bytes, build CPU seconds", table.p, len(table.data), process_time()-starts)
    print("Full-period sign and wrap checks", window_check(table))
    print("Twelve real half-tables in bytes", sum((p//2+8)//8 for p in primes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    main()
