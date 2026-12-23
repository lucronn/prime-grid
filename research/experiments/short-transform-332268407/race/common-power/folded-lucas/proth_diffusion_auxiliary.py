"""Force off-center terms of a theta product to vanish for a single multiplier."""

from hashlib import sha256
from itertools import islice
from math import factorial, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_cartier import multiply
from proth_diffusion_cusps import numerator
from proth_diffusion_slope import direct, known_point
from proth_eta import EXPONENT
from proth_eta_inverse import small_primes


LABEL = 29
LEVEL = 166_096_390


def theta(modulus, row, scale, height):
    limit = isqrt(height // scale)
    result = 0
    for x in range((row + limit) % modulus - limit, limit + 1, modulus):
        result ^= 1 << (scale * x * x)
    return result


def check_product():
    """Independently expand the change of variables for the q^7 row."""
    precision = 4096
    checks = 0
    for modulus in (8, 16, 32, 64):
        for a in range(1, modulus // 2, 2):
            left = multiply(theta(modulus, a, 1, precision - 1),
                            theta(modulus, a, 7, precision - 1), precision)
            right = 0
            for b in range(8):
                first = theta(modulus, a + b * (modulus // 8), 8, precision - 1)
                second = theta(8, b, 7 * modulus * modulus // 8, precision - 1)
                right ^= multiply(first, second, precision)
            assert left == right
            checks += 1
    print("Change of variables, rows and precision", checks, precision)
    t = theta(4, 1, 1, precision - 1)
    t7 = theta(4, 1, 7, precision - 1)
    y = theta(8, 1, 1, precision - 1)
    y7 = theta(8, 1, 7, precision - 1)
    product = multiply(t, t7, precision)
    square = multiply(product, product, precision)
    eighth = theta(4, 1, 8, precision - 1) ^ theta(4, 1, 56, precision - 1)
    assert eighth == product ^ square
    assert multiply(y7, t, precision) == multiply(y, t7, precision) ^ square
    print("Degree-eight relation and the second level-eight row checked")


def check_scaled():
    """Direct two-square counts versus the shifted product on short progressions."""
    total = differences = ones = 0
    for j in (6, 7, 8):
        modulus = 1 << j
        for a in range(3, modulus // 2, 6):
            power = 1 + 7 * a * a
            first_denominator = (power & -power) * (modulus // 2 - 1)
            height = min(first_denominator - 1, 16384)
            series = numerator(j, height)
            product = series
            offsets = []
            i = 1
            while 7 * (modulus // 2 * i * i - a * i) <= height:
                for ell in (-i, i):
                    shift = 7 * (modulus // 2 * ell * ell + a * ell)
                    if shift <= height:
                        product ^= series << shift
                        offsets.append(ell)
                i += 1
            for m in range(j + 1 + j % 2, 2 * j + 4, 2):
                for h in range(2, 60, 3):
                    index = h << (m - j - 1)
                    if index > height:
                        continue
                    n = 1 + (h << m)
                    assert n % 3 == 2
                    raw = len(direct(n)) % 2
                    shifted = raw
                    for ell in offsets:
                        residual = n - 7 * modulus * ell * (modulus * ell + 2 * a)
                        if ell % 3 == 0 and residual > 0:
                            shifted ^= len(direct(residual)) % 2
                    assert (series >> index) & 1 == raw
                    assert (product >> index) & 1 == shifted
                    total += 1
                    ones += raw
                    differences += raw != shifted
    print("Scaled comparisons, raw ones, changed bits without CRT",
          total, ones, differences)
    assert differences > 0


def check_known_prime():
    j, m, a = 44, 93, 13_725
    modulus = 1 << j
    n = 1 + (LABEL << m)
    assert known_point(m, LABEL) == (525975762176665, 102720916647412)
    assert a % 3 == 0 and (1 + 7 * a * a) % 1024 == 0
    assert 1024 * (modulus * modulus - 2 * modulus) > n
    assert 7 * (12 * modulus) * (12 * modulus - 2 * a) > n
    divisors = {-9: 67, -6: 491, -3: 1283, 3: 71, 6: 11, 9: 227}
    for ell, p in divisors.items():
        residual = n - 7 * modulus * ell * (modulus * ell + 2 * a)
        assert residual > 0 and p % 4 == 3 and fmpz(p).is_prime()
        assert residual % p == 0 and residual % (p * p) != 0
    print("Prime control exponent, level, forced zeros", m, j, len(divisors))


def check_central_rows():
    """Check that the matching-index product misses the central coordinates."""
    tests = 0
    for m in (9, 11, 13, 15):
        for h in range(2, 60, 3):
            for x, _ in direct(1 + (h << m)):
                for a in (3, 5, 11, 13):
                    assert x * x % 16 == 1 and (7 * a * a + 1) % 16 == 0
                    assert (x - a) % 8 and (x + a) % 8
                    signed = x if (x - a) % 4 == 0 else -x
                    u, v = (signed + 7 * a) // 4, (signed - a) // 4
                    assert u % 2 and v % 2
                    assert 2 * signed == u + 7 * v and 2 * a == u - v
                    assert x * x + 7 * a * a == 2 * (u * u + 7 * v * v)
                    tests += 1
    print("Central row comparisons", tests)


def root(bits):
    """Lift a solution to 1+7a² = 0 mod 2^bits by one bit at a time."""
    a = 1
    for i in range(3, bits):
        if ((1 + 7 * a * a) >> i) & 1:
            a += 1 << (i - 1)
    assert (1 + 7 * a * a) % (1 << bits) == 0
    return a


def crt_tree(pairs):
    """Combine coprime constraints and keep the modulus tree for verification."""
    levels = [[modulus for _, modulus in pairs]]
    residues = [value for value, _ in pairs]
    while len(residues) > 1:
        moduli = levels[-1]
        next_values = []
        next_moduli = []
        for i in range(0, len(residues) - 1, 2):
            p, q = moduli[i:i+2]
            x, y = residues[i:i+2]
            next_values.append(x + p * (((y - x) * pow(p, -1, q)) % q))
            next_moduli.append(p * q)
        if len(residues) % 2:
            next_values.append(residues[-1])
            next_moduli.append(moduli[-1])
        levels.append(next_moduli)
        residues = next_values
    a = residues[0]
    for moduli in reversed(levels[:-1]):
        residues = [residues[i // 2] % p for i, p in enumerate(moduli)]
    return a, residues


def construct():
    ratio = LABEL << (EXPONENT - 2 * LEVEL)
    bits = ratio.bit_length()
    length = isqrt(ratio // 7)
    assert bits == 32 and length == 23580
    # For 0 < a < M/4 these margins make the last two rows unambiguous.
    assert 7 * length * (2 * length + 1) < 2 * ratio
    assert 7 * (length + 1) * (2 * length + 1) > 2 * ratio
    assert (1 << bits) - ratio >= 1 and LEVEL > bits + 2
    rows = [ell for ell in range(-length, length + 1, 3) if ell]
    primes = (p for p in small_primes(600_000) if p > length and p % 4 == 3)
    witnesses = list(islice(primes, len(rows)))
    assert len(rows) == len(witnesses) == 15_720
    pairs = [(fmpz(root(bits)), fmpz(1 << bits)), (fmpz(0), fmpz(3))]
    for ell, p in zip(rows, witnesses, strict=True):
        square = p * p
        step = pow(2, LEVEL, square)
        constant = 1 + (ratio - 7 * ell * ell) * step * step
        residue = (constant - p) * pow(14 * step * ell, -1, square) % square
        pairs.append((fmpz(residue), fmpz(square)))
    a, residues = crt_tree(pairs)
    assert 0 < a and a.bit_length() < LEVEL - 2
    assert a % 3 == 0 and (1 + 7 * a * a) % (1 << bits) == 0
    # Recompute n and the shifted square separately using their original exponents.
    for ell, p, value in zip(rows, witnesses, residues[2:], strict=True):
        assert p % 4 == 3 and fmpz(p).is_prime()
        square = p * p
        n = 1 + LABEL * pow(2, EXPONENT, square)
        y = int(value) + ell * pow(2, LEVEL, square)
        assert (n + 7 * int(value)**2 - 7 * y**2) % square == p
    raw = int(a).to_bytes((a.bit_length() + 7) // 8, "big")
    print("Rows, first and last prime", len(rows), witnesses[0], witnesses[-1])
    print("Bits in a and 1+7a²", a.bit_length(), (1 + 7 * a * a).bit_length())
    print("SHA-256 of minimal big-endian a", sha256(raw).hexdigest())
    print("Index bit length after removing the stride",
          EXPONENT - LEVEL - 1 + LABEL.bit_length())


def sieve_limit():
    """Exact integer checks for the truncated inclusion-exclusion estimate."""
    j = 166_095_380
    assert EXPONENT - 2 * j == 2047
    assert (1 + LABEL * pow(2, EXPONENT, 7)) % 7 == 5
    assert 7**28 * 2**19 < factorial(28)
    assert 28 * 35 == 980 and (1 << (1020 - 18)) - (1 << 980) > 1 << 1001
    print("At level", j, "more than 2^1001 terms survive trial division to 2^34")


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_product()
    check_scaled()
    check_known_prime()
    check_central_rows()
    construct()
    sieve_limit()
    print("CPU seconds", round(process_time() - start, 4))
