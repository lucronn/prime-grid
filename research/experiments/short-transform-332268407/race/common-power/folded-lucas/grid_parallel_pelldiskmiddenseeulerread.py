"""Exact rank witnesses for arbitrary weighted reads of the Proth theta series."""

from functools import cache
from math import factorial, isqrt

from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddense import SIZE, Q


def constants():
    s, d, a = 83_048_203, 55_365_400, 453_600
    tag, offset = 2**61 - 1, 2**89 - 1
    witness = 1_099_511_629_817
    assert Q == 4 * s and SIZE == 2**27
    assert witness % 120 == 17 and witness < 2**41
    assert tag % 8 == offset % 8 == 7 and SIZE < offset
    assert all(p > 2**40 and fmpz(p).is_prime() for p in (witness, tag, offset))
    assert 2 * (89 + 61 * a) < d
    assert s + d < Q - 2
    assert 30 * (SIZE - 1) + 2 < 2**32
    modulus_bits = s + d + 4 + 41 + 89 + 61 * a
    assert modulus_bits + 11_001 < Q // 2 - 40
    assert (arb(2).log() * 40) < 28
    assert 28**256 * 2**41 < factorial(256)
    assert 256 * 2 ** (40 * 255) < 2 ** (11_000 - 41)
    log_rank = a * arb(tag).log() / arb(2).log()
    assert log_rank > 27_669_599
    print("Period bit bound, rank log2", modulus_bits, log_rank)


def sparse_multiple(weight, prime):
    """Cancel all shifts outside one class by eliminating binary coefficients."""
    lead = (weight & -weight).bit_length() - 1
    base = weight >> lead
    degree = base.bit_length() - 1
    allowed = sum(1 << (prime * i) for i in range(degree + 1))
    pivots = {}
    for offset in range((prime - 1) * degree + 1):
        product, multiplier = base << offset, 1 << offset
        while product & ~allowed:
            bit = (product & ~allowed).bit_length() - 1
            if bit not in pivots:
                pivots[bit] = product, multiplier
                break
            old_product, old_multiplier = pivots[bit]
            product ^= old_product
            multiplier ^= old_multiplier
        else:
            assert product and multiplier
            shift = (product & -product).bit_length() - 1
            assert shift % prime == 0 and multiplier % (1 << shift) == 0
            return lead, multiplier >> shift, product >> shift
    raise AssertionError("Expected a linear dependence")


def positions(mask):
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


@cache
def literal(n):
    """Independently count positive norm representations and fifth-power pairs."""
    assert n % 120 == 17
    first = 0
    for y in range(1, isqrt((n - 5) // 12) + 1):
        rem = n - 12 * y * y
        first += 5 * isqrt(rem // 5) ** 2 == rem
    second = 0
    for start in (1, 9):
        for y in range(start, isqrt((5 * n - 1) // 4) + 1, 10):
            rem = 5 * n - 4 * y * y
            x = isqrt(rem)
            second += x * x == rem and x % 10 in (1, 9)
    assert first % 2 == second % 2
    return first % 2


def control():
    width, prime, tag = 6, 7, 11
    radius, d = 2**16, 14
    step = 30 * radius
    low = [7376, 14922]
    high = [3281, 586]
    roots = [19481, 8239]
    assert (low[1] - low[0]) == 14 * prime**2 * tag
    for z, y, u in zip(low, high, roots, strict=True):
        assert 17 * u**2 == 1 + radius + 120 * (z + (y << d))
        assert u % (prime * tag) == 0 and u % 17
    columns = 0
    for weight in range(1, 1 << width):
        lead, multiplier, product = sparse_multiple(weight, prime)
        assert product & 1 and all(i % prime == 0 for i in positions(product))
        assert multiplier.bit_length() <= (prime - 1) * (width - 1) + 1
        combined = 0
        for shift in positions(multiplier):
            combined ^= weight << shift
        assert combined == product << lead
        for i, y in enumerate(high):
            for j, z in enumerate(low):
                center = 1 + radius + 120 * (z + (y << d))
                total = 0
                for shift in positions(multiplier):
                    start = center + (shift - lead) * step
                    total ^= (
                        sum(literal(start + k * step) for k in positions(weight)) % 2
                    )
                    columns += 1
                assert total == (i == j)
                for shift in positions(product):
                    assert literal(center + shift * step) == (i == j and shift == 0)
    print(
        "Weights, scalar reads, distinct paired counts",
        (1 << width) - 1,
        columns,
        literal.cache_info().currsize,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    constants()
    control()
