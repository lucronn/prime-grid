"""Check fixed and variable square-grid characters and the conditional probe budget."""

from fractions import Fraction
from itertools import product
from math import gcd
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_cm58wrapsquare import factors, label, square_bit


def sign_bit(a, n):
    symbol = fmpz(a).jacobi(n)
    assert symbol != 0
    return int(symbol < 0)


def grid(n, a, b):
    """Both parities directly, using no input factorization."""
    raw = corrected = 0
    half = n // 2
    for x in range(1, half + 1):
        r = x * x % n
        s = a * r % n
        first = 0 < r <= half and b * r % n > half
        second = 0 < s <= half and b * s % n > half
        if first != second:
            raw ^= 1
            d = gcd(x, n)
            corrected ^= gcd(d, n // d) == 1
    return raw, corrected


def local(fs, a, b):
    raw = corrected = 0
    for p, e in fs:
        bit = sign_bit(a, p) & sign_bit(b, p)
        raw ^= bit * ((e + 1) // 2 % 2)
        corrected ^= bit
    return raw, corrected


def grid_checks():
    rng = Random(20261217)
    calls = repeated = 0
    for n in range(17, 2400, 24):
        fs = factors(n)
        units = [a for a in range(1, n) if gcd(a, n) == 1]
        inputs = [(-1, 3), (3, 3)]
        inputs.extend((rng.choice(units), rng.choice(units)) for _ in range(6))
        for a, b in inputs:
            answer = grid(n, a, b)
            assert answer == local(fs, a, b)
            if (a, b) == (-1, 3):
                assert answer[0] == square_bit(fs)
            if len(fs) == 1:
                assert answer[1] == sign_bit(a, n) * sign_bit(b, n)
            calls += 1
        repeated += any(e > 1 for _, e in fs)
    assert grid(17 * 5**4, 2, 2) == (0, 1)
    for exponent in [3, 5, 7, 9]:
        n = 1 + (29 << exponent)
        fs = factors(n)
        assert grid(n, 3, 7) == local(fs, 3, 7)
    print("Mixed grid probes, nonsquarefree moduli, extra sparse probes", calls, repeated, 4)


def residuosity_checks():
    pairs = 0
    for n in (65, 161):
        units = [a for a in range(1, n) if gcd(a, n) == 1]
        positive = {a for a in units if not sign_bit(a, n)}
        squares = {a * a % n for a in units}
        for a, b in product(units, repeat=2):
            if a in positive and b in positive:
                expected = 0
            elif a in positive or b in positive:
                expected = int((a if a in positive else b) not in squares)
            else:
                expected = int(a * b % n in squares)
            assert grid(n, a, b) == (expected, expected)
            pairs += 1
        assert grid(n, -1, 3)[0] == (n - 1 not in squares)
    print("All unit pairs in the semiprime controls", pairs)


def powers():
    checks = 0
    for n in range(17, 4800, 24):
        fs = factors(n)
        first = square_bit(fs)
        second = square_bit([(p, 2 * e) for p, e in fs])
        for t in range(17):
            expected = (t * first + (t // 2) * second) % 2
            assert square_bit([(p, t * e) for p, e in fs]) == expected
            checks += 1
    prime = label(6_600_568, 295)
    composite = label(6_600_578, 295)
    divisor = 16_777_441
    cofactor, remainder = divmod(composite, divisor)
    assert not remainder
    assert all(x % 4 == 1 and fmpz(x).is_prime() for x in (prime, divisor, cofactor))
    print("Power controls and same-exponent ambiguity", checks, prime.bit_length())


def ranks():
    cases = 0
    for omega in range(2, 8):
        for odd_exponents in range(1, 1 << omega):
            vectors = [a for a in range(1 << omega)
                       if (a & odd_exponents).bit_count() % 2]
            pair_rejects = sum((a & b).bit_count() % 2 == 0
                               for a, b in product(vectors, repeat=2))
            diagonal_rejects = sum(a.bit_count() % 2 == 0 for a in vectors)
            expected = Fraction(1, 2)
            if odd_exponents.bit_count() % 2:
                expected -= Fraction(1, 1 << omega)
            assert Fraction(pair_rejects, len(vectors)**2) == expected
            assert Fraction(diagonal_rejects, len(vectors)) == (
                0 if odd_exponents == (1 << omega) - 1 else Fraction(1, 2))
            cases += 1
    print("Sign-vector cases through seven prime factors", cases)


def budget():
    population = 13_332_059
    for generic, diagonal in [(Fraction(3, 4), Fraction(1, 2)), (Fraction(5, 8), 1)]:
        schedule = [generic, generic, diagonal] * 34 + [generic] * 62
        survival = Fraction(1)
        mean = Fraction(0)
        for chance in schedule:
            mean += survival
            survival *= chance
        assert survival * population * 2**64 < 1
        assert mean < Fraction(331, 100)
        print("Pass rates, probes per composite, scaled union bound",
              generic, diagonal, float(mean), float(survival * population * 2**64))
    calls = Fraction(331, 100) * population + 4 * 164
    print("Seconds per probe at the conditional work ceiling", float(26_935_000 / calls))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    grid_checks()
    residuosity_checks()
    powers()
    ranks()
    budget()
    print("CPU seconds", round(process_time() - start, 6))
