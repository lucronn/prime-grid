"""Sum all diagonal indices m for fixed rational rows, simultaneously for every label."""

from collections import Counter
from hashlib import sha256
from math import gcd
from time import process_time

from proth_cm58wrapbatch import (
    FIRST, SIZE, U, ONE, X, ctx, cyclotomic, direct, finite_parts, interval, multiplicities,
)


def components(r, divisor_poly):
    """Periodic coefficients of 1/divisor_poly, including repeated poles."""
    for d, e in multiplicities(r).items():
        period = d << (e-1).bit_length()
        primary = cyclotomic(d)**e
        local = (divisor_poly % (primary*primary)) // primary
        common, inverse, _ = local.xgcd(primary)
        assert common.is_one()
        numerator = inverse*((ONE+X**period)//primary)
        assert numerator.degree() < period
        bits = sum(int(v) << i for i, v in enumerate(numerator.coeffs()))
        yield d, period, bits


def rotate(bits, amount, width, mask):
    return ((bits << amount) & mask) | (bits >> (width-amount))


def progression(period, step, start, length):
    """Binary support of a modular progression after pair cancellation."""
    step %= period
    cycle = period//gcd(period, step)
    length %= 2*cycle
    mask = (1 << period)-1
    # Doubling the prefix appends the same word rotated by its length times step.
    value = 0
    shift = 0
    for bit in bin(length)[2:]:
        value ^= rotate(value, shift, period, mask)
        shift = (2*shift) % period
        if bit == "1":
            value ^= 1 << shift
            shift = (shift+step) % period
    return rotate(value, start % period, period, mask)


def row_bit(r, h, period, bits):
    """For n=4h+1 use every m from floor(r/4)+1 through h-1."""
    lower = r//4+1
    step = 4*h+1+r
    offset = r*h+(r+1)*(r+2)//2
    support = progression(period, step, lower*step-offset, h-lower)
    return (support & bits).bit_count() & 1


def combine(limit, u=U, first=FIRST, probe=None):
    assert 29*first**2*(1 << min(2*u-1, 64)) > limit+1
    tables = {}
    base = ONE
    sizes = Counter()
    for r in range(1, limit+1):
        if r > 1:
            base *= ONE+X**r
        divisor_poly = base*(ONE+X**r)*(ONE+X**(r+3))
        check = 0
        for d, period, bits in components(r, divisor_poly):
            assert (period//d).bit_length() <= 2*u-1
            scale = 29*pow(2, 2*u-1, 2*period) % (2*period)
            values = tables.setdefault(d, bytearray(d))
            cache = {}
            for i in range(d):
                h = scale*(first+6*i)**2 % (2*period)
                if h not in cache:
                    cache[h] = row_bit(r, h, period, bits)
                values[i] ^= cache[h]
            if probe is not None:
                h = scale*(first+12)**2 % (2*period)
                check ^= cache[h]
            sizes.update([period])
        if probe is not None:
            probe.append(check)
    return tables, sizes


def direct_row(n, r):
    """Independent expansion for a reduced input with a small upper degree."""
    h = (n-1)//4
    offset = r*h+(r+1)*(r+2)//2
    last = (h-1)*(n+r)-offset
    if last < 0:
        return 0
    mask = (1 << (last+1))-1
    series = 1
    for j in [*range(2, r+1), r, r+3]:
        while j <= last:
            series ^= (series << j) & mask
            j *= 2
    return sum((series >> t) & 1 for t in range(last, -1, -n-r)) % 2


def controls():
    for period in range(1, 18):
        for step in range(period):
            for length in range(2*period+3):
                expected = 0
                for j in range(length):
                    expected ^= 1 << ((3+step*j) % period)
                assert progression(period, step, 3, length) == expected
    checked = 0
    for n in range(17, 114, 24):
        base = ONE
        total = 0
        for r in range(1, n-5):
            if r > 1:
                base *= ONE+X**r
            parts = components(r, base*(ONE+X**r)*(ONE+X**(r+3)))
            value = sum(row_bit(r, (n-1)//4, p, b) for _, p, b in parts) % 2
            assert value == direct_row(n, r)
            total ^= value
            checked += 1
        finite = sum(finite_parts(n, m) for m in range((n-5)//4+1)) % 2
        literal = sum(direct(n, m) for m in range((n-5)//4+1)) % 2
        assert total ^ finite == literal
    print("Complete small row checks", checked, flush=True)


def describe(tables):
    digest = sha256()
    for d in sorted(tables):
        digest.update(tables[d])
    print("Tables, total length, nonconstant", len(tables), sum(map(len, tables.values())),
          sum(len(set(row)) > 1 for row in tables.values()))
    print("Row digest", digest.hexdigest())
    print("First 64 labels", "".join(str(interval(tables, i, i+1)) for i in range(64)))
    print("Total and eighths", interval(tables, 0, SIZE),
          [interval(tables, j*SIZE//8, (j+1)*SIZE//8) for j in range(8)])


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    controls()
    ready = process_time()
    probe = []
    tables, sizes = combine(231, probe=probe)
    print("Component count, maximum period, label two positive rows", sum(sizes.values()),
          max(sizes), sum(probe))
    describe(tables)
    print("Build, total CPU", process_time()-ready, process_time()-begin)
