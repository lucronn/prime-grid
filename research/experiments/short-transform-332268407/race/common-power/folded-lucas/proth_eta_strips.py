"""Sum the large divisor-pair histograms, using a cubic-root split and exact lines."""

from math import isqrt
from random import Random
from time import process_time

from flint import fmpz

from proth_eta_columns import grouped
from proth_eta_histogram import MODULI, combine, direct, pack


def ceil_div(x, y):
    return -(-x//y)


def simple_root(a, b, c, value, bits):
    """Double the number of correct bits at a root with odd derivative."""
    k = 1
    while k < bits:
        k = min(2*k, bits)
        mod = 1 << k
        error = (a*value+b)*value+c
        value = (value-error*pow(2*a*value+b, -1, mod)) % mod
    return value


def roots(a, b, c, bits):
    """Disjoint arithmetic progressions solving a*t^2+b*t+c=0 modulo 2^bits.

    At least one of a,b must be odd. A singular square root can stand for
    exponentially many individual roots, all represented by one stride.
    """
    if b % 2:
        for t in (0, 1):
            if ((a+b)*t+c) % 2 == 0:
                yield simple_root(a, b, c, t, bits), 1 << bits
        return

    assert a % 2
    half = b//2
    delta = (half*half-a*c) % (1 << bits)
    if delta == 0:
        stride = 1 << ((bits+1)//2)
        yield -half*pow(a, -1, stride) % stride, stride
        return

    v = (delta & -delta).bit_length()-1
    if v % 2:
        return
    k = v//2
    remaining = bits-v
    odd = delta >> v
    if odd % (1 << min(remaining, 3)) != 1:
        return
    if remaining <= 2:
        choices = (1,)
    else:
        # (1+2u)^2 = odd. The two u roots have odd derivative.
        u = simple_root(1, 1, (1-odd)//4, 0, remaining-2)
        choices = (1+2*u, -1-2*u)
    stride = 1 << (k+max(1, remaining-1))
    inv = pow(a, -1, stride)
    for value in choices:
        yield ((value << k)-half)*inv % stride, stride


def below_product(a, b, c, limit, lo, hi):
    """Closed subintervals of [lo, hi] with a*t^2+b*t+c < limit, a != 0."""
    delta = b*b+4*a*(limit-c)
    if a > 0:
        if delta <= 0:
            return
        bound = isqrt(delta-1)
        start = max(lo, ceil_div(-bound-b, 2*a))
        end = min(hi, (bound-b)//(2*a))
        if start <= end:
            yield start, end
        return
    if delta < 0:
        yield lo, hi
        return
    bound = isqrt(delta)
    first_end = min(hi, (b-bound-1)//(-2*a))
    last_start = max(lo, ceil_div(b+bound+1, -2*a))
    if lo <= first_end:
        yield lo, first_end
    if last_start <= hi:
        yield last_start, hi


def directions(d, base):
    """Supply the last convergent of d/base with denominator at most J."""
    numerator, denominator = d, base
    r0, r, s0, s = 1, 0, 0, 1
    bound = 1
    while numerator:
        quotient, remainder = divmod(denominator, numerator)
        r1 = quotient*r+r0
        s1 = quotient*s+s0
        while bound < s1:
            yield bound, r, s, s*d-r*base
            bound *= 2
        r0, r = r, r1
        s0, s = s, s1
        numerator, denominator = remainder, numerator


def strip_lines(x, z, base, maximum, limit):
    """Generate disjoint line segments (j0, y0)+t*(s,w), 0<=t<=length-1."""
    d = -z*z % base
    c = -z*((x*z-1)//base) % base
    assert maximum < base
    for low, r, s, w in directions(d, base):
        if low > maximum:
            break
        high = min(maximum, 2*low-1)
        top = (limit-1)//low
        first = ceil_div(min(-w*low, -w*high)-s*c, base)
        last = (s*top+max(-w*low, -w*high)-s*c)//base
        assert last-first <= 1
        for k in range(first, last+1):
            j = low+(k*pow(r, -1, s)-low) % s
            if j > high:
                continue
            y = (w*j+s*c+k*base)//s
            lo, hi = 0, (high-j)//s
            if w > 0:
                lo = max(lo, ceil_div(-y, w))
                hi = min(hi, (top-y)//w)
            else:
                lo = max(lo, ceil_div(y-top, -w))
                hi = min(hi, y//(-w))
            # b-a=(z-x)+base*(y-j) must be strictly positive.
            minimum = j-y+int(z <= x)
            if w > s:
                lo = max(lo, ceil_div(minimum, w-s))
            elif w < s:
                hi = min(hi, (-minimum)//(s-w))
            elif minimum > 0:
                continue
            if lo <= hi:
                yield j+s*lo, y+w*lo, s, w, hi-lo+1


def progressions(x, m, bits):
    """Yield (first a, stride of a, length, h0, linear, quadratic), h=2+3*label."""
    cut = 3 << bits
    base_bits = (m+bits+4)//3
    base = 1 << base_bits
    power = m-2*base_bits
    scale = 1 << power
    limit = cut*scale
    assert 0 < x < base and x % 2 == 1 and cut < base and power > 0
    if x > cut and x % 3:
        h = -pow(2, -m, x) % x
        if h < cut and h % 3 == 2:
            yield x, 0, 1, h, 0, 0

    z = pow(x, -1, base)
    maximum = (isqrt((cut << m)-1)-x)//base
    for j, y, s, w, length in strip_lines(x, z, base, maximum, limit):
        left, right = x+base*j, z+base*y
        assert cut < left < right
        a = s*w
        b = (left*w+right*s)//base
        c = (left*right-1)//(base*base)
        assert (left*w+right*s) % base == 0
        assert left*right == 1+c*base**2
        if length == 1:
            if c < limit and c % scale == 0 and (c//scale) % 3 == 2:
                yield left, 0, 1, c//scale, 0, 0
            continue
        for lo, hi in below_product(a, b, c, limit, 0, length-1):
            for start, step in roots(a, b, c, power):
                # Split by t mod 3 to enforce h=2 mod 3.
                pos = lo+(start-lo) % step
                for t in range(pos, min(hi+1, pos+3*step), step):
                    h = ((a*t+b)*t+c)//scale
                    if h % 3 != 2:
                        continue
                    skip = 3*step
                    lin = skip*(2*a*t+b)
                    quad = a*skip*skip
                    assert lin % scale == quad % scale == 0
                    yield (left+base*s*t, base*s*skip, 1+(hi-t)//skip,
                           h, lin//scale, quad//scale)


def add_block(rows, count, h, linear, quadratic):
    """XOR all labels of the progression, using one period or less per table."""
    assert h % 3 == 2 and linear % 3 == quadratic % 3 == 0
    initial, slope, curve = h//3, linear//3, quadratic//3
    for i, q in enumerate(MODULI):
        whole, rem = divmod(count, q)
        indices = range(rem, q) if whole % 2 else range(rem)
        for n in indices:
            label = (initial+n*(slope+n*curve)) % q
            rows[i] ^= 1 << label


def expand(block):
    start, stride, count, h, linear, quadratic = block
    for n in range(count):
        yield start+stride*n, (h+n*(linear+n*quadratic))//3


def scan(x, m, bits):
    """Independent direct test of every a in one column."""
    cut = 3 << bits
    base = 1 << ((m+bits+4)//3)
    w = 1 << m
    found = []
    checked = 0
    for left in range(x, isqrt(cut*w-1)+1, base):
        if left <= cut or left % 3 == 0:
            continue
        h = -pow(w, -1, left) % left
        checked += 1
        if h % 3 == 2 and h < cut and left*left < 1+w*h:
            found.append((left, h//3))
    return checked, found


def complete(m, bits):
    base = 1 << ((m+bits+4)//3)
    cut = 3 << bits
    pairs, small = [], []
    rows = [0]*len(MODULI)
    blocks = multi = 0
    for x in range(1, base, 2):
        found = []
        for block in progressions(x, m, bits):
            blocks += 1
            multi += block[2] > 1
            add_block(rows, *block[2:])
            found.extend(expand(block))
        assert sorted(found) == scan(x, m, bits)[1]
        pairs.extend(found)
    # Compare the WHOLE graph against factorizations, including the prefix.
    labels = []
    for t in range(1 << bits):
        n = 1+((2+3*t) << m)
        tau = 1
        for _, exponent in fmpz(n).factor():
            tau *= int(exponent)+1
        if tau % 4 == 2:
            labels.append(t)
        small.extend(t for d in range(1, cut, 2) if n % d == 0)
    assert tuple(rows) == direct(t for _, t in pairs)
    assert combine(rows, direct(small)) == direct(labels)
    print("Complete graph m,bits,pairs,blocks,multiple", m, bits, len(pairs), blocks, multi)
    return len(pairs)


def controls():
    tests = 0
    for bits in range(1, 9):
        for a in range(-4, 5):
            for b in range(-4, 5):
                if not (a | b) & 1:
                    continue
                for c in range(-6, 7):
                    actual = []
                    for start, stride in roots(a, b, c, bits):
                        actual.extend(range(start, 1 << bits, stride))
                    expected = [t for t in range(1 << bits) if (a*t*t+b*t+c) % (1 << bits) == 0]
                    assert sorted(actual) == expected
                    if a:
                        hits = [i for lo, hi in below_product(a, b, c, bits, -12, 17)
                                for i in range(lo, hi+1)]
                        assert hits == [t for t in range(-12, 18) if (a*t+b)*t+c < bits]
                    tests += 1
    # A singular root set with an exponential number of lifts.
    assert list(roots(1, 0, 0, 500)) == [(0, 1 << 250)]
    for length in (1, 2, 19, 41, 1234, 10**6+9):
        rows = [0]*len(MODULI)
        add_block(rows, length, 2, 6, 9)
        for q, row in zip(MODULI, rows):
            expected = 0
            for n in range(length % (2*q)):
                expected ^= 1 << ((2*n+3*n*n) % q)
            assert row == expected
    print("Quadratic congruence checks", tests)
    total = sum(complete(m, k) for m, k in ((13, 3), (17, 4), (21, 6), (25, 7), (27, 8)))
    print("Total tail pairs", total)


def quartic_checks():
    expected = [s for s in range(1, 71) if s % 3]
    assert len(expected) == 47
    checked = 0
    for r in (150, 300):
        m, bits = 4*r-1, 26
        unit = 1 << r
        base = 1 << ((m+bits+4)//3)
        for s in range(-70, 71):
            if not s:
                continue
            for c in (-1, 1):
                x = (c-2*s*unit) % base
                actual = [pair for block in progressions(x, m, bits) for pair in expand(block)]
                wanted = []
                if c == 1 and s in expected:
                    left = 1-2*s*unit+2*s*s*unit*unit
                    label = (8*s**4-2)//3
                    assert left*(left+4*s*unit) == 1+((2+3*label) << m)
                    wanted = [(left, label)]
                assert actual == wanted, (m, s, c, actual, wanted)
                checked += 1
    print("Complete quartic columns checked", checked)
    rows = direct((8*s**4-2)//3 for s in expected)
    assert pack(rows).hex() == "c4b9178800142612000004414470c41948980030148000094400000001080421"
    print("Quartic parity contribution", pack(rows).hex())


def benchmark(m, bits, seeds):
    reference = []
    tested = 0
    start = process_time()
    for x in seeds:
        checks, equal = scan(x, m, bits)
        reference.extend(equal)
        tested += checks
    elapsed = process_time()-start
    start = process_time()
    for _ in range(50):
        values = [pair for x in seeds for block in progressions(x, m, bits)
                  for pair in expand(block)]
        assert sorted(values) == sorted(reference)
    time_per_run = (process_time()-start)/50
    print("Columns, m, bits, checks, hits", len(seeds), m, bits, tested, len(reference))
    print("CPU seconds direct, by lines, ratio", elapsed, time_per_run, elapsed/time_per_run)


def match_columns(m, x, planted_label=None):
    """Compare two whole mirrored classes against every corresponding half-size seed."""
    power = m//2
    base = 1 << ((m+30)//3)
    assert 0 < x < base and x % 2
    seeds = range(x, 1 << power, base)
    start = process_time()
    other = sorted(grouped(m, 1 << 26, seeds))
    other_rows = direct(t for _, t in other)
    elapsed = process_time()-start
    if planted_label is not None:
        assert any(label == planted_label for _, label in other)
    start = process_time()
    for _ in range(100):
        rows = [0]*len(MODULI)
        result = []
        for residue in (x, base-x):
            for block in progressions(residue, m, 26):
                add_block(rows, *block[2:])
                result.extend(expand(block))
        assert sorted(result) == other and tuple(rows) == other_rows
    per_run = (process_time()-start)/100
    print("Matched m, paired seeds, hits", m, len(seeds), len(other))
    print("CPU seconds paired, by lines, ratio", elapsed, per_run, elapsed/per_run)


if __name__ == "__main__":
    controls()
    quartic_checks()
    # One deliberately planted factor and 12 unrelated fixed columns.
    planted = (1-2*67*(1 << 21)) % (1 << 37)
    assert any(t == (8*67**4-2)//3 for block in progressions(planted, 83, 26)
               for a, t in expand(block))
    benchmark(83, 26, [planted])
    rng = Random(20261217)
    benchmark(65, 26, [rng.randrange(1, 1 << 31, 2) for _ in range(12)])
    match_columns(143, rng.randrange(1, 1 << 57, 2))
    match_columns(155, (1-2*67*(1 << 39)) % (1 << 61), (8*67**4-2)//3)
