"""Two-block ranks for the screened six-coordinate aggregate modulo 127."""
from functools import lru_cache
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_depth import FACTORS, MAX_SMALL_CONDUCTOR, N, TWO, W
from grid_affine_root_mass import BITS, LEAVES, WHEEL
from grid_affine_two_buckets import CAPACITY, aggregate
from grid_strip_holdout import small_primes


SCREEN = 1 << 22
LIMIT = 75_700_000
DIGITS = 15_828_722
K_BITS = N-BITS*LEAVES-WHEEL.bit_length()


def bit_sum(primes):
    if not len(primes):
        return 0
    first = int(primes[0]).bit_length()
    last = int(primes[-1]).bit_length()
    return first*len(primes) + sum(len(primes)-int(primes.searchsorted(1 << j))
                                   for j in range(first, last))


def tag_sizes():
    """Upper-bound both products by summing integral prime bit lengths."""
    divisors = list(small_primes(isqrt(LIMIT)))
    segment = 1 << 20
    masks = tags = mask_bits = tag_bits = 0
    for start in range(23, LIMIT+1, segment):
        flags = np.ones(min(LIMIT+1-start, segment), dtype=bool)
        for p in divisors:
            flags[max(p*p-start, (-start) % p)::p] = False
        primes = np.flatnonzero(flags)+start
        small = primes[primes < SCREEN]
        usable = primes[(primes > SCREEN) & (primes % 256 != 1)]
        masks += len(small)
        mask_bits += bit_sum(small)
        tags += len(usable)
        tag_bits += bit_sum(usable)
    assert (masks, mask_bits, tags, tag_bits) == (295939, 6180279, 4104682, 104397285)
    print("Screen primes and bits, unsplit primes and bits", masks, mask_bits, tags, tag_bits)
    return tags, mask_bits+tag_bits


def bounds():
    tags, product_bits = tag_sizes()
    assert WHEEL == 128*W < MAX_SMALL_CONDUCTOR and WHEEL*2**29 == W*2**36 < 2**60
    error = arb("0.05")/(28*TWO.log())**2
    primes = (TWO**29*(1-error)-TWO**28*(1+error))/(29*TWO.log())
    assert primes > 2**20 + N//28 + 2 and LIMIT < 2**28
    assert K_BITS == 221_243_915
    low = DIGITS*arb(127).log()/TWO.log()
    assert 110_621_947 < low < 110_621_948
    # Accommodate either the base-127 cut or the binary cut.
    assert 110_621_947-product_bits-29 > 44000
    assert K_BITS-110_621_950-product_bits-29 > 44000
    density = arb(W)/prod(p-1 for p in FACTORS)/(N*TWO.log())
    assert TWO**-44000 < density/TWO**32
    assert density/24 > TWO**-30 and density/4 > TWO**-28
    assert TWO**-33 + TWO**(1+110_621_950-K_BITS) < TWO**-32
    print("Log2 digit cutoff, auxiliary prime count above", low.str(15), primes.str(12))
    for rows, width, group in ((1120, 32768, 4), (320, 131072, 5), (384, 131072, 6)):
        assert rows >= 61+group and (61+group)*width <= CAPACITY*group
        assert width % 127 and 60 % group == 0 and (60*width//group+1) % 127
        assert width < SCREEN and K_BITS-18-width.bit_length() > product_bits
        print("Width, log2 rank above, promised log2 rank above",
              width, tags-30, tags-(width-1)-28)


def minor():
    """Four actual packed readings with a common bitmap on each crossing."""
    x = 1 << 40
    step = 768
    start = (x+step-1)//step
    block = 127**2
    stride = 512
    columns = (14477, 15192, 14932, 15647)
    rows = (122000, 117710, 88785, 109520)
    assert {(c+stride)//block for c in columns} == {0, 1}
    assert stride <= start//(2**18*8)
    forbidden = np.fromiter((p for p in small_primes(isqrt(3*x)) if p % 256 != 1),
                            dtype=np.int64)

    def label(a):
        return 257+step*a

    @lru_cache(maxsize=None)
    def survivor(a):
        assert start <= a < 2*start+start//2**18
        n = label(a)
        assert x < n < 3*x
        if n % 5 == 0:
            return None
        # A larger remaining prime is one modulo 256 by the label congruence.
        return int(not np.any(n % forbidden == 0))

    def line(a, b, length):
        return [survivor(a+i*b) for i in range(length)]

    def reading(sequence):
        screened = [v for v in sequence if v is not None]
        return aggregate((1+i//4, mark) for i, mark in enumerate(screened))

    full_start = next(a for a in range(start, start+256) if fmpz(label(a)).is_prime())
    empty_start = next(a for a in range(start, start+5) if label(a) % 5 == 0)
    full = line(full_start, 5, 8)
    empty = line(empty_start, 5, 8)
    assert None not in full and full[0] == 1 and empty == [None]*8
    prefixes = [62*full+4*empty, 66*full]
    # For the promised case, every nonempty prefix position survives, but
    # 13 divides the label. The final line has a second guard at index 1.
    inert = next(a for a in range(start, start+65) if label(a) % 13 == 0 and label(a) % 5)
    fixed = 60*line(inert, 65, 2)
    assert fixed == [0]*120
    patterns = [set(), set()]
    recovered = []
    promised = []
    packed = set()
    for u, h in enumerate(rows):
        ordinary_row, promised_row = [], []
        for v, c in enumerate(columns):
            a = h*block+c
            assert start <= a < a+stride < 2*start
            assert label(a+8*stride) % 13 == 0
            if u == v:
                assert fmpz(label(a)).is_prime()
            for j, p in enumerate((7, 11)):
                if (u ^ v) & (1 << j):
                    assert label(a) % p == 0
            values = []
            for j in range(2):
                active = line(a+j*stride, stride, 8)
                patterns[j].add(tuple(m is None for m in active))
                left, right = [reading(prefix+active) for prefix in prefixes]
                packed.update((left, right))
                values.append((right-left) % 127)
            ordinary_row.append((values[0]-values[1])*pow(8, -1, 127) % 127)
            active = line(a, 40, 2)
            assert label(a+40) % 13 == 0 and active == [int(u == v), 0]
            promised_row.append(reading(fixed+active) % 127)
        recovered.append(ordinary_row)
        promised.append(promised_row)
    assert all(len(pattern) == 1 and any(next(iter(pattern))) for pattern in patterns)
    identity = [[int(u == v) for v in range(4)] for u in range(4)]
    assert recovered == identity
    assert promised == [[31*v for v in row] for row in identity]
    print("Distinct packed readings, masked patterns", len(packed), patterns)
    print("Four-reading minor", recovered)
    print("Promised minor", promised)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    bounds()
    minor()
    print("CPU seconds", round(process_time()-started, 3))
