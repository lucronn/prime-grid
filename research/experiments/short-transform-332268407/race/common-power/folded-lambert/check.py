"""Binary series, independent CRT witnesses, and the dyadic obstruction."""
from math import gcd, isqrt
from pathlib import Path
import json
import sys

PRECISION = 1 << 14
MASK = (1 << PRECISION) - 1


def mul(a, b):
    """Carryless multiplication, keeping coefficients below PRECISION."""
    if b.bit_count() < a.bit_count():
        a, b = b, a
    result = 0
    while a:
        term = a & -a
        result ^= b << (term.bit_length() - 1)
        a ^= term
    return result & MASK


def U(a):
    return sum(1 << j for j in range(a.bit_length() // 2 + 1) if a >> (2 * j) & 1)


def parity(n):
    """Count 4u² + 3v² = n with u,v positive odd by direct integer arithmetic."""
    count = 0
    for v in range(1, isqrt(n // 3) + 1, 2):
        rest = n - 3 * v * v
        u = isqrt(rest // 4)
        if u % 2 and 4 * u * u == rest:
            count += 1
    return count % 2


def series():
    roots = range(1, isqrt(PRECISION - 1) + 1, 2)
    x = sum(1 << (u * u) for u in roots)
    y = sum(1 << (3 * u * u) for u in roots if 3 * u * u < PRECISION)
    z = x ^ y
    # Compute s independently from the Lambert sum.
    coeff = bytearray(PRECISION)
    for d in range(1, PRECISION, 2):
        if d % 3:
            for n in range(d, PRECISION, d):
                coeff[n] ^= 1
    s = sum(1 << i for i, bit in enumerate(coeff) if bit)
    assert s ^ mul(s, s) == z
    assert mul(z, mul(s ^ 1, s ^ 1)) == x and mul(z, mul(s, s)) == y
    assert mul(x, y) == mul(mul(z, z), mul(z, z))
    half_mask = (1 << (PRECISION // 2)) - 1
    for base in (s, s ^ 1):
        powers = [1]
        for j in range(1, 33):
            powers.append(mul(powers[-1], base))
            assert U(powers[j]) == powers[(j + 1) // 2] & half_mask

    x2 = mul(x, x)
    f = mul(mul(x2, x2), y)
    direct = sum(parity(n) << n for n in range(7, PRECISION, 8))
    assert f == direct
    # A right shift loses the last digit of the truncation. That digit is odd,
    # so it cannot affect the following even section.
    y_inf = U(((x << 1) ^ (x >> 1)) & MASK)
    paired = ((f << 1) ^ (f >> 1)) & MASK
    compressed = mul(y_inf, mul(x, mul(z, z))) & half_mask
    assert U(paired) == compressed
    assert U(U((f << 1) & MASK)) == U(compressed)
    return dict(coefficients=PRECISION, monomial_checks=64, representation_ones=f.bit_count(),
                dyadic_parities=[(f >> (2**j - 1)) & 1 for j in range(3, 15)])


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def witness(target):
    shifts = range(3, 7)
    other = [j for j in shifts if j != target]
    # Solve k odd and 2^target k - 1 = 1 mod 3, then append the three
    # exact-valuation congruences in pairwise coprime moduli.
    k = next(k for k in (1, 3, 5) if (2**target * k - 1) % 3 == 1)
    modulus = 6
    for j, ell in zip(other, (5, 11, 17)):
        assert prime(ell) and ell % 3 == 2 and (2**abs(j - target) - 1) % ell
        b = ell * ell
        residue = (ell + 1) * pow(2**j, -1, b)
        k += modulus * ((residue - k) * pow(modulus, -1, b) % b)
        modulus *= b
    assert gcd(2**target * k - 1, 2**target * modulus) == 1
    while not prime(2**target * k - 1):
        k += modulus
    for j, ell in zip(other, (5, 11, 17)):
        assert (2**j * k - 1) % (ell * ell) == ell
    bits = [parity(2**j * k - 1) for j in shifts]
    assert bits == [int(j == target) for j in shifts]
    return dict(target=target, k=k, prime=2**target * k - 1, bits=bits)


def dyadic():
    # The published primality of M_r is an external premise.
    r = 136_279_841
    at_prime = (pow(2, r, 24) - 1) % 24
    at_zero = (pow(2, r + 3, 25) - 1) % 25
    assert at_prime == 7 and at_zero % 5 == 0 and at_zero != 0
    return dict(published_prime_exponent=r, prime_mod_24=at_prime,
                zero_exponent=r + 3, zero_input_mod_25=at_zero)


if __name__ == "__main__":
    report = dict(series=series(), witnesses=[witness(j) for j in range(3, 7)], dyadic=dyadic())
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(report, out, indent=2)
            out.write("\n")
    assert report == json.loads(path.read_bytes())
    print(report)
