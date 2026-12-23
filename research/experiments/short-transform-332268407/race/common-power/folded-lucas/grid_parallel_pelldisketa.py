"""Binary theta identities for the 17 mod 240 disk and a short Sturm certificate."""

from math import isqrt
from time import process_time

from flint import arb, fmpz

from grid_parallel_pelldisk import M, T
from grid_parallel_pelldiskfold import direct_count

LENGTH = 8192


def multiply(left, right, length=LENGTH):
    """Carryless polynomial product, retaining exponents below length."""
    mask = (1 << length) - 1
    left &= mask
    right &= mask
    if left.bit_count() > right.bit_count():
        left, right = right, left
    result = 0
    while left:
        lowest = left & -left
        result ^= right << (lowest.bit_length() - 1)
        left ^= lowest
    return result & mask


def power(series, exponent, length=LENGTH):
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, series, length)
        exponent >>= 1
        if exponent:
            series = multiply(series, series, length)
    return result


def square_class(residue):
    return sum(
        1 << ((a * a - residue) // 15)
        for a in range(1, isqrt(15 * (LENGTH - 1) + residue) + 1)
        if a * a % 15 == residue
    )


def euler(period, residues):
    value = 1
    mask = (1 << LENGTH) - 1
    for n in range(1, LENGTH):
        if n % period in residues:
            value ^= (value << n) & mask
    return value


def theta():
    """λ(z) from the two square sequences, independently of the products."""
    return sum(
        1 << (scale * n * n) for scale in (1, 5) for n in range(1, isqrt((LENGTH - 1) // scale) + 1)
    )


def sturm(r, s):
    # The symmetric weight-15 relation, squared to remove the character.
    index = 225 * 4 * 6 // (3 * 5)
    bound = 30 * index // 12
    assert bound == 900 and 2 * (15 + 15 * LENGTH) > bound
    a = power(r, 5)
    b = (power(s, 5) << 1) & ((1 << LENGTH) - 1)
    left = power(a ^ b, 3)
    right = multiply(multiply(r, s), power(a, 2) ^ multiply(a, b) ^ power(b, 2))
    assert left == right
    print("Sturm bound for square, checked terms before squaring in z", bound, LENGTH)


def quintic(lam):
    """Verify the rational expressions at z and z^5 without series division."""
    a = euler(25, {5, 20}) << 1
    b = euler(25, {10, 15})
    lam5 = sum(1 << (5 * i) for i in range((LENGTH + 4) // 5) if (lam >> i) & 1)
    top = power(a, 5)
    denominator = top ^ power(b, 5)
    assert multiply(lam5, denominator) == top
    assert multiply(lam, denominator) == top ^ multiply(a, power(b, 4)) ^ multiply(b, power(a, 4))

    depth = 143_067_666
    log_step = M * arb(2).log()
    ceiling = arb(3).log() + depth * arb(5).log()
    assert ceiling - arb(5).log() < log_step + arb(T - 1).log()
    assert ceiling > log_step + arb(T).log()
    print("Quintic depth for full prefix of last disk index", depth)


def identities():
    r = square_class(1)
    s = square_class(4)
    sturm(r, s)

    # Derive D from its definition by retaining the even exponents of R.
    even = sum(1 << i for i in range(0, LENGTH, 2))
    d_even = r & even
    euler_one = euler(1, {0})
    euler_five = euler(5, {0})
    a = euler(5, {1, 4})
    b = euler(5, {2, 3})
    assert multiply(r, a) == multiply(s, b) == power(euler_one, 2)
    assert multiply(d_even, power(a, 16)) == power(euler_one, 8)
    assert r == euler(20, {0, 1, 8, 9, 10, 11, 12, 19})
    assert s == euler(20, {0, 3, 4, 7, 10, 13, 16, 17})
    assert d_even == euler(80, {0, 8, 24, 32, 40, 48, 56, 72})

    mask = (1 << LENGTH) - 1
    lam = theta()
    quintic(lam)
    x = lam ^ power(lam, 2)
    numerator = (power(a, 5) << 1) & mask
    assert multiply(lam, power(b, 5) ^ numerator) == numerator
    assert multiply(x, euler_one) == (power(euler_five, 5) << 1) & mask
    assert multiply(r, power(1 ^ lam, 3)) == d_even
    t = multiply(lam, multiply(power(1 ^ lam, 4), power(1 ^ x, 5)))
    assert t == (power(r, 15) << 1) & mask
    assert (lam & ~even) == multiply(x, 1 ^ x)
    print("λ, R, D, T terms below cutoff", *(v.bit_count() for v in (lam, r, d_even, t)))
    return lam, multiply(d_even, power(r, 16))


def inverse_unit(lam, length):
    """Compute L(u)=u/z(u) from L(λ(z))=λ(z)/z by triangular elimination."""
    mask = (1 << length) - 1
    remainder = (lam >> 1) & mask
    basis = 1
    unit = 0
    for i in range(length):
        if (remainder >> i) & 1:
            unit |= 1 << i
            remainder ^= basis
        basis = multiply(basis, lam, length)
    assert remainder == 0
    return unit


def progression(lam, expected, unit, row, length, step, shift):
    """Select a single shifted section, then substitute λ into the resulting short series."""
    offset, rem = divmod(shift + step - 17, 15)
    assert rem == 0 and 0 <= offset < step and length % step == 0
    count = length // step
    section = multiply(row, power(unit, offset, length), length)
    result = 0
    for t in reversed(range(count)):
        bit = (section >> (offset + step * t)) & 1
        result = multiply(result, lam, count) ^ bit
    result = multiply(result, 1 ^ power(lam, 3, count), count)
    for t in range(count):
        n = shift + step * (1 + 15 * t)
        assert n % 240 == 17
        mark = (result >> t) & 1
        assert mark == (expected >> (offset + step * t)) & 1 == direct_count(n) % 2
    print("Step, shift, entries, marks after composing λ", step, shift, count, result.bit_count())


def transformed(lam, expected):
    """Read the original circle series via the reciprocal of the inverse θ coordinate."""
    length = 2048
    assert length < LENGTH and length & (length - 1) == 0
    unit = inverse_unit(lam, length)
    # Powers of 2 at least length kill every positive-degree term of a binary unit.
    root = pow(15, -1, length)
    prefactor = multiply(
        power(0b11, 98 * root % length, length),
        power(0b111, 14 * pow(3, -1, length) % length, length),
        length,
    )
    row = multiply(prefactor, power(unit, 17 * root % length, length), length)
    progression(lam, expected, unit, row, length, 16, 1)
    progression(lam, expected, unit, row, length, 256, 241)
    marks = primes = checked = 0
    composite_marks = []
    for k in range(length):
        n = 17 + 15 * k
        bit = (row >> k) & 1
        assert bit == (expected >> k) & 1
        if n % 240 == 17:
            assert bit == direct_count(n) % 2
            prime = int(fmpz(n).is_prime())
            assert prime <= bit
            if bit and not prime:
                composite_marks.append(n)
            marks += bit
            primes += prime
            checked += 1
        row = multiply(row, unit, length)
    assert (checked, marks, primes) == (128, 62, 56)
    assert composite_marks == [5537, 16337, 16577, 17297, 28577, 29057]
    print("Transformed coefficients, circle checks, marks, primes", length, checked, marks, primes)
    print("Composite marks", composite_marks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    transformed(*identities())
    print("CPU seconds", process_time() - start)
