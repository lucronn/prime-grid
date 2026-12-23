"""Unshifted fifth power, exact high contribution and recurrence control."""

from math import isqrt

from flint import ctx, nmod_poly

from grid_parallel_pelldiskmiddense import (
    DEGREE,
    SIZE,
    Q,
    R,
    Z,
    tail_from_remainder,
    word_from_poly,
)

EXPECTED = 0x6894884FCAED65C9FFADB099EA45DD41E6E08A4F097F4411102B8E


def exponents(d, n):
    """Support of the unary series S_{d,1} through degree n."""
    return [(x * x - 1) // d for x in range(1, isqrt(d * n + 1) + 1) if x * x % d == 1]


def binary_product(a, b, n):
    values = bytearray(n)
    for i in a:
        for j in b:
            if i + j >= n:
                break
            values[i + j] ^= 1
    return values


def section_check():
    # Compare all coefficients of F and all repeated shifted sections
    # to the same unshifted prefix of T^5.
    length = 1 << 15
    n = 15 * length
    t = exponents(40, n)
    fifth = binary_product(t, [4 * x for x in t], n)
    original = binary_product(exponents(24, length), exponents(10, length), length)
    assert original == fifth[2::15]
    rows = 0
    for _ in range(4):
        assert original == fifth[2::15]
        shifted = original[::4]
        unshifted = fifth[2::60]
        assert shifted == unshifted
        rows += len(shifted)
        original = original[2::16]
        fifth = fifth[::16]
    print("Initial coefficients and sampled marks", length, rows)


def tail_by_steps():
    """Sum the four progressions using the constant second difference 60."""
    bound = isqrt(1 + 30 * (SIZE - 1))
    answer = nmod_poly([], 2)
    ratio = Z.pow_mod(60, R)
    indices = []
    for r in (1, 11, 19, 29):
        power = Z.pow_mod((r * r - 1) // 30, R)
        update = Z.pow_mod(2 * r + 30, R)
        for x in range(r, bound + 1, 30):
            indices.append((x * x - 1) // 30)
            answer += power
            power = power * update % R
            update = update * ratio % R
    tail = word_from_poly(tail_from_remainder(answer, SIZE))
    assert tail == EXPECTED
    print("Square marks, largest and sum", len(indices), max(indices), sum(indices))
    print(
        "Remainder and tail",
        format(word_from_poly(answer), "054x"),
        format(tail, "054x"),
    )
    return sorted(indices)


def high_rows(q):
    """Independently visit the high y classes at full label width."""
    period = 1 << q
    high = 1 << (q // 4 + 10)
    max_x = isqrt(5 * (1 + period * (1 + 30 * (SIZE - 1))))
    assert max_x < period // 2
    indices = []
    tested = 0
    for start in (1, high - 1):
        for y in range(start, max_x // 2 + 1, high):
            if y % 10 not in (1, 9):
                continue
            tested += 1
            rhs = 5 + 5 * period - 4 * y * y
            inv = 1
            bits = 3
            while bits < q + 1:
                bits = min(2 * bits - 2, q + 1)
                inv = inv * (3 - rhs * inv * inv) // 2 % (1 << bits)
            x = rhs * inv % period
            x = min(x, period - x)
            assert (x * x - rhs) % (2 * period) == 0
            if x % 10 not in (1, 9):
                continue
            j, rem = divmod(x * x + 4 * y * y - 5 - 5 * period, 150 * period)
            if not rem and 0 <= j < SIZE:
                assert x % high in (1, high - 1)
                indices.append(j)
    print("Full-width high rows, y tests, hits", q, tested, len(indices))
    return sorted(indices)


def tail_by_recurrence(positions):
    """Forward impulse recurrence for the coefficients of 1/R."""
    characteristic = R.reverse()
    initial = word_from_poly(R.inverse_series_trunc(DEGREE))
    value = nmod_poly([], 2)
    for position in positions:
        assert position < SIZE - DEGREE
        value += Z.pow_mod(SIZE - DEGREE - position, characteristic)
    word = 0
    for i in range(DEGREE):
        bit = (initial & word_from_poly(value)).bit_count() % 2
        word |= bit << i
        value = Z * value % characteristic
    return word


def bounds():
    h = Q // 4 + 8
    m = Q // 2
    assert Q % 4 == 0 and h <= m - 3 and m % 4 == 2
    kmax = 1 + 30 * (SIZE - 1)
    # For a>=h and nonzero w, |w|>=3. After multiplying by 5,
    # the norm inequality gives 25Qk >= 36*2^(4a)-60*2^(2a).
    assert 25 * kmax < 35 * (1 << (4 * h - Q))
    assert 60 < 1 << (2 * h)
    print("Repeated steps, cut, isolated valuation", Q // 4 - 1, h, m - 1)


def gap_control():
    """A small window with one label, using positive exponents only."""
    # At depth zero, N_0=17. 16^34 is one modulo 17².
    step = 34
    assert pow(16, step, 17**2) == 1
    ratios = []
    for t in (2, 3):
        n = 1 + (1 << (4 + 4 * t * step))
        quotient, rest = divmod(n, 17)
        assert not rest and quotient % 17 == 1
        ratios.append(isqrt(quotient) ** 2 == quotient)
    assert sum(ratios) <= 1
    print("Square quotients at the two shifted exponents", ratios)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    bounds()
    section_check()
    positions = tail_by_steps()
    assert high_rows(44) == positions
    assert tail_by_recurrence(positions) == EXPECTED
    gap_control()
