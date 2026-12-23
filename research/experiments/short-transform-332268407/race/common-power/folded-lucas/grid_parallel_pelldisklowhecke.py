"""Check dyadic scale compression and its cost on the prime-grid labels."""

from fractions import Fraction
from math import gcd, isqrt, prod

from flint import ctx, fmpz

from grid_parallel_pelldisk import M, T
from grid_parallel_pelldiskprune import scale_bits
from grid_strip_holdout import small_primes


def scale_parity(n, j, primitive_at=1):
    """Literal odd-square enumeration, optionally removing common prime divisors."""
    coefficient = 8 * 4**j
    parity = 0
    for b in range(1, isqrt(n // coefficient) + 1, 2):
        rest = n - coefficient * b * b
        a = isqrt(rest)
        if a * a == rest and gcd(a, b, primitive_at) == 1:
            parity ^= 1
    return parity


def check_compression(step, shift, count):
    """Compare packed products on the original labels with dilated circle counts."""
    labels = range(1, 15 * count, 15)
    cumulative = 0
    for j, bits in enumerate(scale_bits(step, shift, labels)):
        if j > 3:
            break
        cumulative ^= bits
        multiplier = 9 ** (2**j - 1)
        for i, label in enumerate(labels):
            n = shift + step * label
            assert n % 240 == 17
            target = multiplier * n
            actual = scale_parity(target, j)
            assert actual == (cumulative >> i) & 1
            if j:
                unit = scale_parity(target, j, 3)
                assert unit == actual ^ scale_parity(target // 9, j)
    assert j >= 3
    print("Step, shift, labels, cumulative comparisons", step, shift, count, 4 * count)


def primitive_cost(h):
    """Count square-residue products per baseline pair, or zero for an inert factor."""
    cost = 1
    for p in small_primes(h):
        if h % p:
            continue
        if p % 8 not in (1, 3):
            return 0
        cost *= 3 if p == 3 else (p - 1) // 2
        h //= p
        while h % p == 0:
            h //= p
            cost *= p
    return cost


def check_witness():
    """An actual reduced prime with the prescribed slope at levels zero through six."""
    x, y = 2475, 2986
    n = x * x + 2 * y * y
    assert n == 1 + 256 * (1 + 15 * 6239)
    assert fmpz(n).is_prime() and y * pow(x, -1, 256) % 256 == 254
    assert scale_parity(n, 0)
    tests = hits = 0
    smallest = {}
    for h in range(1, 258, 8):
        cost = primitive_cost(h)
        assert not cost or cost**3 >= h**2
        modulus = 15 * h
        squares = {a * a % modulus for a in range(modulus)}
        for j in range(1, 7):
            coefficient = 8 * 4**j
            pairs = sum(
                gcd(square, h) == 1 and (h * n - coefficient * square) % modulus in squares
                for square in squares
            )
            assert pairs == 2 * cost
            actual = scale_parity(h * n, j, h)
            # Multiplication by -1 + 2 sqrt(-2) changes the y coordinate to 2a-b.
            expected = 0
            for b in range(-isqrt(h // 2), isqrt(h // 2) + 1):
                a = isqrt(h - 2 * b * b)
                if a * a + 2 * b * b == h and gcd(a, b) == 1:
                    expected ^= (2 * a - b) % (2 ** (j + 2)) == 2 ** (j + 1)
            assert actual == expected
            tests += 1
            if actual:
                assert 9 * h >= 1 + coefficient and cost
                smallest.setdefault(j, h)
                hits += 1
    print("Prime, dilation and dissection checks, primitive hits", n, tests, hits)
    print("First detecting h by level, h <= 257", smallest)


def check_bounds():
    split = [p for p in small_primes(100) if p > 3 and p % 8 in (1, 3)]
    used = []
    for p in split:
        if prod(used) * p > T:
            break
        used.append(p)
    assert used == [11, 17, 19, 41, 43] and p == 59
    ratio = prod(Fraction(p - 1, 2 * p) for p in used)
    assert ratio == Fraction(151200, 6263939)
    assert Fraction(3, 2) / ratio < 63
    print("Small h cost ratio bound, nominal saving cap", ratio, float(Fraction(3, 2) / ratio))
    assert 1 + 15 * (T - 1) > 2**29 and 1080 < 2**11
    exponent = 1 + 2 * (M + 29 - 11) // 3
    assert exponent == 221_461_885
    print("Lower bound exponent on padded slots", exponent)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    for args in ((256, 1, 128), (256, 241, 64), (4096, 3841, 16)):
        check_compression(*args)
    check_witness()
    check_bounds()
