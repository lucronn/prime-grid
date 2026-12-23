"""Exact two-coordinate quotient selectors and a scaled GMP comparison."""
from math import gcd, isqrt, lcm
from random import Random
from statistics import median
from time import process_time

from gmpy2 import is_prime, mpz, powmod, primorial


Q = 12_595_762_810_509_136_963


class SharedRadix:
    """One constant divisor and one optional preinverse for a whole group."""

    def __init__(self, m, x):
        self.shift = m - 1
        self.mask = (mpz(1) << self.shift) - 1
        self.x = mpz(x)
        self.y = (self.x << self.shift) + 1
        self.width = self.x.bit_length()
        self.digit_mask = (mpz(1) << self.width) - 1
        self.inverse = (mpz(1) << (2 * self.width)) // self.x

    def preinverse_division(self, value):
        """Long division by x using the same two small products in each limb."""
        negative = value < 0
        if negative:
            value = -1 - value
        width = self.width
        top = max(0, (value.bit_length() - 1) // width)
        quotient = mpz(0)
        remainder = mpz(0)
        for j in range(top, -1, -1):
            next_digit = (value >> (j * width)) & self.digit_mask
            digit = (remainder * self.inverse) >> width
            remainder = (remainder << width) + next_digit - digit * self.x
            while remainder >= self.x:
                digit += 1
                remainder -= self.x
            quotient = (quotient << width) + digit
        if negative:
            return -1 - quotient, self.x - 1 - remainder
        return quotient, remainder


class Label:
    def __init__(self, shared, u, s):
        self.shared = shared
        self.u = u
        self.d = 2 * s
        self.d2 = self.d**2
        self.A = u * u + self.d2
        self.M = shared.y * u
        assert self.M > max(16 * self.d2, 8 * self.A)
        assert 16 * u * self.d2 + 3 < 1 << 63

    def split(self, value, preinverse):
        shared = self.shared
        high = value >> shared.shift
        low = value & shared.mask
        if preinverse:
            coarse, w = shared.preinverse_division(high)
        else:
            coarse, w = divmod(high, shared.x)
        if self.u == 1:
            k = coarse
        else:
            k, v = divmod(coarse, self.u)
            w += shared.x * v
        residual = (w << shared.shift) + low - self.u * k
        correction, rest = divmod(residual, self.M)
        return k + correction, rest

    def advance(self, a, b, bit, preinverse):
        db = self.d * b
        real = ((a - db) * (a + db)) << bit
        cross = (a * b) << (bit + 1)
        carry, low = self.split(real, preinverse)
        high, b = self.split(cross + carry, preinverse)
        extra, a = divmod(low - self.d2 * high, self.M)
        return a, b + extra

    def canonical_quotient(self, a, b):
        """Compute floor((a+bM)/n) using only short quotient divisions."""
        k, v = divmod(self.A * b, self.M)
        carry, w = divmod(self.A * a - k * self.d2, self.M)
        y = v + carry
        if y < 0:
            return k - 1
        if y > self.M or (y == self.M and w >= self.d2):
            return k + 1
        return k

    def selector(self, a, b, two_to_e, q):
        # Here q>A and q does not divide n.
        k = self.canonical_quotient(a, b)
        small = self.M % q
        n_mod = (small * small + self.d2) * pow(self.A, -1, q) % q
        return ((two_to_e - a % q - (b % q) * small) * pow(n_mod, -1, q) + k) % q


def run_controls(m, x, slopes, expand=False):
    shared = SharedRadix(m, x)
    common = lcm(*(u for u, s in slopes))
    w = 1 + (x << (m - 2))
    exponent = common * common * x * w << (m - 2)
    small_power = pow(2, exponent, Q)
    steps = 0
    for u, s in slopes:
        label = Label(shared, u, s)
        assert w % label.A == 0
        n = 1 + (u * u * x * (w // label.A) << m)
        expected = pow(2, exponent, n * Q) // n
        if expand:
            assert expected == ((1 << exponent) // n) % Q
        for preinverse in (False, True):
            a, b = mpz(2), mpz(0)
            for digit in bin(exponent)[3:]:
                a, b = label.advance(a, b, int(digit), preinverse)
                assert 0 <= a < label.M and abs(b) < 2 * label.M
                steps += 1
            assert label.canonical_quotient(a, b) == (a + b * label.M) // n
            assert label.selector(a, b, small_power, Q) == expected
    print("m, E bits, labels, steps across both paths:", m, exponent.bit_length(),
          len(slopes), steps)


def choose_x(m, modulus, lower=0):
    x = lower + (-pow(2, 2 - m, modulus) - lower) % modulus
    if x % 2 == 0:
        x += modulus
    return x


def controls():
    run_controls(8, 1, [(1, 1), (3, 1)], expand=True)
    modulus = 5 * lcm(*range(1, 26, 2))**2
    run_controls(160, choose_x(160, modulus), [(1, 1), (7, 3), (9, 1), (11, 1)])
    slopes = [(u, s) for u in range(1, 12, 2) for s in range(1, 12, 2) if gcd(u, s) == 1]
    modulus = lcm(*(u * u + 4 * s * s for u, s in slopes))
    run_controls(331, choose_x(331, modulus), slopes)


def chain_length():
    limit = 566_083
    common = primorial(limit) // 2
    for p in range(3, isqrt(limit) + 1, 2):
        if is_prime(p):
            power = p * p
            while power <= limit:
                common *= p
                power *= p
    assert common.bit_length() == 816_504
    square = common * common
    assert 1 << 1_633_006 <= square < 7 << 1_633_004
    length = 2 * 125_000_000 - 4 + 2 * 41_096_440 + square.bit_length()
    print("Full exponent bits:", length, "if u=1 throughout:", length - 1_633_006)


def benchmark(bits, steps):
    """Same base and chain of squares for all methods. Excludes setup."""
    m = 3 * bits // 8
    width = bits // 8
    u, s = 313_421, 169_049
    denominator = u * u + 4 * s * s
    lower = (1 << width) + Random(bits).getrandbits(width - 1)
    x = choose_x(m, denominator, lower)
    shared = SharedRadix(m, x)
    label = Label(shared, u, s)
    n = (label.M**2 + label.d2) // label.A
    assert n * label.A == label.M**2 + label.d2
    base = mpz(1) << (n.bit_length() - 1)
    init_b, init_a = divmod(base, label.M)
    exponent = mpz(1) << steps
    reference = powmod(base, exponent, n)

    def ordinary():
        value = base
        for _ in range(steps):
            value = value * value % n
        return value

    def halves(preinverse):
        a, b = init_a, init_b
        for _ in range(steps):
            a, b = label.advance(a, b, 0, preinverse)
        return a, b

    methods = (lambda: powmod(base, exponent, n), ordinary,
               lambda: halves(False), lambda: halves(True))
    times = []
    for method in methods:
        samples = []
        for _ in range(3):
            start = process_time()
            result = method()
            samples.append((process_time() - start) * 1e6 / steps)
            if isinstance(result, tuple):
                a, b = result
                result = (a + b * label.M) % n
            assert result == reference
        times.append(round(median(samples), 2))
    print("n bits, steps, median us/step [powmod, square %, split, preinverse]:",
          n.bit_length(), steps, times)


if __name__ == "__main__":
    controls()
    chain_length()
    for size, count in [(8192, 128), (32768, 96), (131072, 64), (524288, 24), (2097152, 12)]:
        benchmark(size, count)
