"""Jacobi bisection on the binary prefixes of (2^E K - 2)/2, K odd."""

from collections import Counter
from math import gcd, isqrt
from random import Random

from binary_rank import check_prime, lucas_trace
from character import jacobi
from structure import primes_through


def binomial_mod(a, b, odd, modulus):
    """Reduce F(a,b) = 2^a K^max(b,0) - K^max(-b,0) without expanding it."""
    left = pow(2, a, modulus) * pow(odd, max(b, 0), modulus)
    return (left - pow(odd, max(-b, 0), modulus)) % modulus


def small_jacobi(value, a, b, odd):
    """Jacobi(value / F(a,b)) for a small signed value and positive odd F > 1."""
    if value == 0:
        return 0
    residue = binomial_mod(a, b, odd, 8)
    sign = -1 if value < 0 and residue % 4 == 3 else 1
    value = abs(value)
    twos = (value & -value).bit_length() - 1
    value >>= twos
    if twos % 2 and residue in (3, 5):
        sign = -sign
    if value % 4 == residue % 4 == 3:
        sign = -sign
    return sign * jacobi(binomial_mod(a, b, odd, value), value)


def binomial_jacobi(exponent, odd, index):
    """Evaluate the Jacobi symbol (K·2^i − 1 | K·2^E − 1) by exponent Euclid."""
    if odd <= 0 or odd % 2 == 0 or not 1 <= index < exponent:
        raise ValueError("Require K positive odd and 1 <= i < E")
    limit = isqrt(exponent * odd.bit_length()) + 2
    a, b = index, 1
    c, d = exponent, 1
    sign = 1
    while a > limit:
        # Swap numerator F(a,b) and denominator F(c,d) by reciprocity.
        if binomial_mod(a, b, odd, 4) == binomial_mod(c, d, odd, 4) == 3:
            sign = -sign
        quotient, remainder = divmod(c, a)
        power = d - quotient * b
        # Modulo F(a,b), 2^a K^b = 1. Clearing negative K powers
        # introduces this factor. If b=0 no inverse of K is needed.
        correction = max(-d, 0) - max(-power, 0)
        if correction % 2:
            sign *= small_jacobi(odd, a, b, odd)
        # After the first step b,d have opposite signs or one is zero.
        # The invariant |ad-bc| = E-i bounds each new |power| by E/a.
        c, d = a, b
        a, b = remainder, power

    value = (odd ** max(b, 0) << a) - odd ** max(-b, 0)
    return sign * small_jacobi(value, c, d, odd)


def prefix_value(odd, length):
    """Materialize one prefix explicitly, only for checking or proof setup."""
    shift = length - (odd - 1).bit_length()
    if shift <= 0:
        return (odd - 1) >> -shift
    return (odd << shift) - 1


def prefix_witness(exponent, odd):
    """Return (prefix length, symbol). A zero exposes a nonunit.

    For symbol -1, q is the prefix at the returned length and P=4q-2
    is a Lucas parameter. The search itself only handles short integers.
    """
    if exponent < 3 or odd <= 0 or odd % 2 == 0:
        raise ValueError("Require E >= 3 and K positive odd")
    head = (odd - 1).bit_length()
    # (N-1)/2 is the binary head K-1 followed by E-1 ones. Its first
    # and last prefixes have opposite signs since N is 7 modulo 8.
    left, right = 1, head + exponent - 1
    while right - left > 1:
        middle = (left + right) // 2
        if middle <= head:
            symbol = small_jacobi(prefix_value(odd, middle), exponent, 1, odd)
        else:
            symbol = binomial_jacobi(exponent, odd, middle - head)
        if symbol == 0:
            return middle, 0
        if symbol == 1:
            left = middle
        else:
            right = middle
    # The transition appends 1 because doubling preserves the sign.
    return right, -1


def binomial_controls():
    rng = Random(8413)
    counts = Counter()
    for trial in range(2500):
        exponent = rng.randrange(32, 2500)
        odd = rng.randrange(1, 4096, 2) if trial % 11 else 1
        index = rng.randrange(1, exponent)
        result = binomial_jacobi(exponent, odd, index)
        assert result == jacobi((odd << index) - 1, (odd << exponent) - 1)
        counts[result] += 1
    # Include a unit numerator, an exact zero remainder, a negative even
    # remainder and an axis where K shares a factor with 2^a - 1.
    for exponent, odd, index in ((32, 1, 1), (96, 1, 48), (96, 3, 48), (108, 3, 72)):
        assert binomial_jacobi(exponent, odd, index) == jacobi(
            (odd << index) - 1, (odd << exponent) - 1)
    print("seeded Jacobi symbols", dict(counts), "edge cases", 4)


def witness_controls():
    primes = primes_through(2**11)
    counts = Counter()
    for base_exponent in range(9, 17):
        for multiplier in range(1, 65):
            number = (multiplier << base_exponent) - 1
            prime = all(number % p for p in primes if p*p <= number)
            twos = (multiplier & -multiplier).bit_length() - 1
            exponent, odd = base_exponent + twos, multiplier >> twos
            length, symbol = prefix_witness(exponent, odd)
            q = prefix_value(odd, length)
            assert q == int(bin((number - 1)//2)[2:2+length], 2)
            assert jacobi(q, number) == symbol
            if symbol == 0:
                assert 1 < gcd(q, number) < number and not prime
                counts["nonunits"] += 1
                continue
            parameter = 4*q - 2
            assert q % 2 and jacobi(q//2, number) == 1
            assert jacobi(parameter - 2, number) == 1
            assert jacobi(parameter + 2, number) == -1
            assert (lucas_trace(parameter, (number + 1)//4, number) == 0) == prime
            assert check_prime(number, -1, parameter, exponent) == prime
            counts["prime" if prime else "composite"] += 1
    assert prefix_witness(3, 1) == (2, -1)
    print("prefix checks on 512 raw inputs", dict(counts), "plus N=7")


if __name__ == "__main__":
    binomial_controls()
    witness_controls()
