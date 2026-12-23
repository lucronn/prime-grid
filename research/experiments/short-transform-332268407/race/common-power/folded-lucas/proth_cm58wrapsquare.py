"""Check the complete square grid in the cyclic diagonal calculation."""

from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_cm58wrapbatch import finite_parts


def factors(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def square_bit(prime_powers):
    return sum((e + 1) // 2 for p, e in prime_powers if p % 12 == 7) % 2


def folded_grid(n):
    """Every parity on representatives r of the pairs {r,-r}, including zero."""
    values = bytearray((n + 1) // 2)
    for x in range(1, (n + 1) // 2):
        r = x * x % n
        values[min(r, n - r)] ^= 1
    return values


def profile_controls():
    checked = ones = zero_bits = 0
    for n in range(3, 1024, 2):
        fs = factors(n)
        order_set = {p**a for p, e in fs if p % 4 == 3 for a in range(e, 0, -2)}
        grid = folded_grid(n)
        kernel = prod(p**(e // 2) for p, e in fs)
        assert grid[0] == (kernel - 1) // 2 % 2
        zero_bits += grid[0]
        for r in range(1, len(grid)):
            assert grid[r] == (n // gcd(n, r) in order_set)
            checked += 1
            ones += grid[r]
    print("Folded profiles, positive coordinates, ones, zero-coordinate ones", 511, checked,
          ones, zero_bits)


def diagonal_controls():
    checked = terms = ones = repeats = 0
    for n in range(17, 6144, 24):
        width = (n - 5) // 4
        finite = square = 0
        for m in range(1, width + 1):
            root = isqrt(m * n - 1)
            term = (root - root // 3, root, root // 3)[m % 3] & 1
            answer = finite_parts(n, m)
            assert answer ^ term == (m % 3 == 2)
            finite ^= answer
            square ^= term
        grid = folded_grid(n)
        fs = factors(n)
        assert sum(grid[1::3]) % 2 == square == square_bit(fs)
        assert finite == 1 ^ square
        checked += 1
        terms += width
        ones += square
        repeats += any(e > 1 for p, e in fs)
    print("Diagonal controls, terms, square ones, repeated inputs", checked, terms, ones, repeats)


def label(index, exponent):
    return 1 + (29 * (3073 + 6 * index)**2 << exponent)


def family_controls():
    counts = {"prime": 0, "square_one": 0, "profile_zero_composite": 0}
    for index in range(2048):
        n = label(index, 19)
        fs = factors(n)
        assert prod(p**e for p, e in fs) == n
        prime = bool(fmpz(n).is_prime())
        assert prime == (len(fs) == 1 and fs[0][1] == 1)
        bit = square_bit(fs)
        assert not (prime and bit)
        counts["prime"] += prime
        counts["square_one"] += bit
        counts["profile_zero_composite"] += not prime and all(p % 4 == 1 for p, _ in fs)
    print("M=19, first 2048 inputs", counts)

    prime = label(6_600_568, 295)
    composite = label(6_600_578, 295)
    p = 16_777_441
    q, remainder = divmod(composite, p)
    assert remainder == 0 and (prime.bit_length(), composite.bit_length()) == (351, 351)
    assert all(x > 2**24 and x % 4 == 1 and fmpz(x).is_prime() for x in (prime, p, q))
    assert pow(3, prime // 2, prime) == prime - 1
    assert pow(3, composite // 2, composite) != composite - 1
    print("M=295, both profiles identically zero, composite factors", p, q)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    profile_controls()
    diagonal_controls()
    family_controls()
    print("CPU seconds", round(process_time() - start, 6))
