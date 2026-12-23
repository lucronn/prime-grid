"""Check the two-block rank argument and an explicit minor with both carries."""
from math import isqrt, prod
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_depth import FACTORS, MAX_SMALL_CONDUCTOR, N, TWO, W
from grid_affine_parity import K_BITS, WIDTH, compile_reader, primitive
from grid_strip_holdout import small_primes

CUT = 110_621_950
TAG_LIMIT = 75_178_417


def count_tags():
    """Bound the product by summing the bit lengths, with a segmented sieve."""
    divisors = list(small_primes(isqrt(TAG_LIMIT)))
    size = 1 << 20
    count = bit_sum = 0
    for start in range(4097, TAG_LIMIT+1, size):
        flags = np.ones(min(size, TAG_LIMIT+1-start), dtype=bool)
        for p in divisors:
            offset = max(p*p-start, (-start) % p)
            flags[offset::p] = False
        tags = np.flatnonzero(flags)+start
        count += len(tags)
        first = int(tags[0]).bit_length()
        last = int(tags[-1]).bit_length()
        bit_sum += first*len(tags)
        for bits in range(first, last):
            bit_sum += len(tags)-int(tags.searchsorted(1 << bits))
    return count, bit_sum


def rank_bound():
    tags, tag_bits = count_tags()
    assert (tags, tag_bits) == (4_403_579, 110_615_791)
    small_bits = prod(p for p in small_primes(4096) if p > 19).bit_length()
    assert small_bits == 5788
    # Count auxiliary primes r in (2^29,2^30] using the theta estimates.
    theta_error = arb("0.05")/(29*TWO.log())**2
    choices = (TWO**30*(1-theta_error)-TWO**29*(1+theta_error))/(30*TWO.log())
    assert choices > N//29+2
    assert 4*W <= MAX_SMALL_CONDUCTOR and 4*W*2**30 < 2**56
    assert WIDTH == 2**26
    margin = CUT-30-small_bits-tag_bits
    available = K_BITS-CUT-tag_bits-30
    assert margin == 341 and available == 6149
    density = arb(W)/prod(p-1 for p in FACTORS)/(N*TWO.log())
    # First charge low-column truncation, then impose the tag conditions.
    assert TWO**-margin < density/TWO**32
    assert (tags+1)*TWO**(-available) < density/100
    assert TWO**(CUT-K_BITS+1)+TWO**-44 < TWO**-43
    assert density/18 > TWO**-30
    print("Tags, tag bit sum, low tail exponent, row surplus", tags, tag_bits,
          margin, available)
    print("Log2 rank strictly above", tags-30)


def minor(read):
    low = 1 << 15
    stride = low//2
    tags = (5, 7, 11)
    modulus = 9*prod(tags)
    increments = (2772, 990, 945)
    columns = (25229, 3746, 1964, 25526, 15779, 28946, 13304, 12611)
    rows = (535498, 527182, 529558, 552427, 534553, 526237, 556333, 541087)
    for i, delta in enumerate(increments):
        assert delta % (modulus//tags[i]) == 0 and delta % tags[i]
    for v, c in enumerate(columns):
        assert c % modulus == (974+sum(d for i, d in enumerate(increments)
                                      if v & (1 << i))) % modulus
    assert {(c+stride)//low for c in columns} == {0, 1}
    masks = []
    for u, h in enumerate(rows):
        before = after = 0
        for v, c in enumerate(columns):
            a = low*h+c
            assert 2**34 <= a < a+stride < 2**35
            first = 5+8*a
            step = 8*stride
            assert (first+4*step) % 9 == 3
            if u == v:
                assert fmpz(first).is_prime()
            for j, prime in enumerate(tags):
                if (u ^ v) & (1 << j):
                    assert first % prime == 0
            bits = [primitive(first+i*step) for i in range(5)]
            left = read(first, step, 4)[0]
            right = read(first+step, step, 4)[0]
            assert left == sum(bits[:4]) % 2 and right == sum(bits[1:]) % 2
            before |= left << v
            after |= right << v
        assert before ^ after == 1 << u
        masks.append((before, after))
    print("8-by-8 row pairs yielding an identity by XOR", masks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    rank_bound()
    with TemporaryDirectory() as directory:
        minor(compile_reader(directory))
