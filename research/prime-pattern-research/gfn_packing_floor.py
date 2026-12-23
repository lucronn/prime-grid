"""Exact arithmetic bounds for power-of-two packings of the GFN square."""

from fractions import Fraction
from itertools import product
from math import prod

from structure import progression_primes, strong_prime_check


LOW = 256 * 3_256_033_567
HIGH = 256 * 3_536_515_888
ORIGINAL = 2_198_863_872


def small_rings():
    """Exercise signed carries and the square-norm identity over the integers."""
    cases = wrong_wrap = 0
    for radix, n in product((8, 32), (2, 4, 8)):
        modulus = radix**n + 1
        target = (modulus - 2) // (radix - 1) * (radix // 2)
        choices = range(-3, 3) if n <= 4 else range(-1, 2)
        for k in product(choices, repeat=n):
            d = [radix // 2 + radix*k[i] - k[i-1] for i in range(n)]
            d[0] += 2*k[-1]
            value = sum(x * radix**i for i, x in enumerate(d))
            assert value % modulus == target
            if k[-1]:
                assert (value - 2*k[-1]) % modulus != target
                wrong_wrap += 1

            square = [0]*n
            for i, x in enumerate(d):
                for j, y in enumerate(d):
                    if i+j < n:
                        square[i+j] += x*y
                    else:
                        square[i+j-n] -= x*y
            assert sum(x * radix**i for i, x in enumerate(square)) % modulus == target**2 % modulus
            rotated = d
            correlation_energy = 0
            for _ in range(n):
                correlation_energy += sum(x*y for x, y in zip(d, rotated))**2
                rotated = [-rotated[-1], *rotated[:-1]]
            energy = sum(x*x for x in d)
            assert sum(x*x for x in square) == correlation_energy >= energy**2
            assert energy >= n * (radix // 2 - 1)**2
            assert max(map(abs, square))**2 >= n * (radix // 2 - 1)**4
            cases += 1
    print("Integral carry cases, wrong wraps rejected", cases, wrong_wrap)


def paired_counts(m):
    """Charge one wide product for each pair or leftover column."""
    shared = (m + 1) // 2
    # The high slope is needed before the lift weight is known.
    wide = shared
    additions = 0
    for columns, rows in ((m, 1), (m + 1, m + 3)):
        pairs, leftover = divmod(columns, 2)
        wide += rows * (pairs + leftover)
        additions += 2*rows*pairs
    carry = 2*wide + 3 + 3*m + 1 + 4*m + 4*m
    expected = m*m + 17*m + 9
    if m % 2 == 0:
        expected += m + 1
    assert carry == expected
    return carry, additions


def packings():
    assert LOW**5 > 2**198
    assert (1 << (23 + 16)) * (LOW + 1) < LOW**2
    print("s, minimum fields, relaxed halves / 2^20, paired halves per square")
    winners = []
    for s in range(23, 0, -1):
        n, width = 1 << s, 1 << (23 - s)
        # log2(Q) > log2(sqrt(n) R^2 / 8), with log2(B) > 198/5.
        bound = Fraction(s, 2) + Fraction(396*width, 5) - 3
        m = (5*s + 792*width - 30) // 320 + 1
        assert 32*(m - 1) <= bound < 32*m
        carry, additions = paired_counts(m)
        transform = 3*m*n*(s - 1) + 13*m*(n // 2)
        total = transform + carry*n
        relaxed = transform + (m*m + 17*m + 9)*n
        assert total >= relaxed >= ORIGINAL
        if relaxed == ORIGINAL:
            winners.append((s, m))
        if s <= 17:
            assert m > 158 * (1 << (17 - s))
            assert m*m*n > 158**2 * (1 << 17) > ORIGINAL
        else:
            print(s, m, relaxed / (1 << 20), total)
        if s == 21:
            assert (carry, additions, total) == (317, 178, ORIGINAL)
        if s == 20:
            assert (carry, additions, total) == (807, 548, 2_244_476_928)
            ceiling = Fraction(ORIGINAL - transform, n)
            target = ceiling - Fraction(ORIGINAL, 100*n)
            assert ceiling == Fraction(1527, 2) and target == Fraction(74253, 100)
            print("21-field break-even and 1% carry limits", float(ceiling), float(target))
            print("21-field total increase (%)", 100*(total - ORIGINAL)/ORIGINAL)
    assert winners == [(21, 11)]


def field_products():
    n = 1 << 20
    primes = progression_primes(n, (1 << 31) - 1)
    assert primes == [q for q in range(n + 1, 1 << 31, n) if strong_prime_check(q)]
    wide = primes[-21:][::-1]
    signed = [q for q in primes if 7*q < 1 << 33][-21:][::-1]
    assert len(wide) == len(signed) == 21
    for name, fields in (("wide", wide), ("signed", signed)):
        q = prod(fields)
        print(name, "k", [p // n for p in fields])
        print("Q/R² at high, low", q / HIGH**16, q / LOW**16)
    assert 12_348 * HIGH**16 < prod(wide) < 12_349 * HIGH**16
    assert prod(signed) < LOW**16
    envelope = sum(p // 2 for p in wide) * (wide[0] // 2)
    assert envelope > (1 << 63) - 1
    print("Uniform dot envelope before lift terms", envelope)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    small_rings()
    packings()
    field_products()
