"""Produce the quadratic family's saved residue using two sparse moduli."""

from math import gcd
from random import Random
from statistics import median
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz

from grid_parallel_pelldiskmidnine import SIZE, Q, label
from grid_parallel_pelldiskmidnineproof import (
    ORDER_BITS,
    signed_schedule,
    supported,
    verify,
)


def size_ok(q, j):
    """A common sufficient bound for five scalar and three paired folds."""
    return q % 8 == 6 and j >= 0 and q // 2 >= 5 * (4 * (1 + 10 * j)).bit_length() + 5


class Scalar:
    """Reduce scalar squares by the monic sparse multiple 5N."""

    def __init__(self, q, j):
        if not size_ok(q, j):
            raise ValueError("Unsupported sparse reduction parameters")
        self.q = q
        self.u = q // 2
        self.ell = 1 + 10 * j
        self.d = 5 * self.ell**2 - 2
        self.n = label(gmp.mpz(1) << self.u, j)
        self.modulus = 5 * self.n
        self.mask = (gmp.mpz(1) << (2 * q)) - 1

    def fold(self, value):
        high = value >> (2 * self.q)
        low = value & self.mask
        shifted = (high * self.ell << (self.u + 2)) - self.d * high
        return low - 5 * high + (shifted << self.q)

    def square_run(self, value, steps):
        for _ in range(steps):
            value *= value
            for _ in range(5):
                value = self.fold(value)
        return value

    def adjust(self, value, direction):
        if direction > 0:
            return self.fold(value << 1)
        return (value + (value & 1) * self.modulus) >> 1

    def decode(self, value):
        return value % self.n


class Gaussian:
    """Reduce paired squares by H-iL, with norm 5N."""

    def __init__(self, q, j):
        if not size_ok(q, j):
            raise ValueError("Unsupported sparse reduction parameters")
        self.q = q
        self.u = q // 2
        self.ell = 1 + 10 * j
        self.g = 5 * self.ell**2 - 4
        low_l = (self.ell * pow(2, self.u, self.g) - 2) % self.g
        if gcd(low_l, self.g) != 1:
            raise ValueError("Singular Gaussian coordinates")
        self.correction = -5 * self.ell**2 * pow(low_l, -1, self.g) % self.g
        t = gmp.mpz(1) << self.u
        self.h = (gmp.mpz(1) << q) - 2 * self.ell * t - 1
        self.l = self.ell * t - 2
        self.mask = (gmp.mpz(1) << q) - 1
        self.n = label(t, j)

    def fold(self, x, y):
        h, k = x >> self.q, y >> self.q
        real = (x & self.mask) + h + 2 * k
        imag = (y & self.mask) + k - 2 * h
        real += ((2 * h - k) * self.ell) << self.u
        imag += ((h + 2 * k) * self.ell) << self.u
        return real, imag

    def square_run(self, value, steps):
        x, y = value
        for _ in range(steps):
            x, y = (x + y) * (x - y), (x * y) << 1
            for _ in range(3):
                x, y = self.fold(x, y)
        return x, y

    def adjust(self, value, direction):
        x, y = value
        if direction > 0:
            return self.fold(x << 1, y << 1)
        e, f = x & 1, y & 1
        return (x + e * self.h + f * self.l) >> 1, (y + f * self.h - e * self.l) >> 1

    def decode(self, value):
        x, y = value
        ell = self.ell
        # R = ell^2 L + H(L + 4 - 2 ell^2). Expand it for sparse multiplication.
        ry = (ell * y << (3 * self.u)) + ((2 - 4 * ell**2) * y << self.q)
        ry += ((5 * ell**3 - 5 * ell) * y << self.u) - 2 * y
        c = (y % self.g) * self.correction % self.g
        result, rem = divmod(self.g * x + ry + c * self.n, self.g)
        assert rem == 0
        return result % self.n


def produce(q, j, r, *, paired):
    """Replay the signed schedule, returning both checkpoint and terminal value."""
    if not supported(q, j, r):
        raise ValueError("Unsupported checkpoint")
    ring = Gaussian(q, j) if paired else Scalar(q, j)
    value = (gmp.mpz(4), gmp.mpz(0)) if paired else gmp.mpz(4)
    for count, direction in signed_schedule(q, j):
        value = ring.adjust(ring.square_run(value, count), direction)
    value = ring.square_run(value, q - r - 1)
    checkpoint = ring.decode(value)
    return checkpoint, ring.decode(ring.square_run(value, r - 1))


def reduced():
    total = pairs = singular = passes = 0
    for q in range(70, 519, 56):
        for j in range(64):
            for r in range(q // 2 + 1, 4 * q // 7 + 1):
                if not supported(q, j, r):
                    continue
                n = label(1 << (q // 2), j)
                expected = (
                    pow(2, 5 * (n - 1) >> (r + 1), n),
                    pow(2, 5 * (n - 1) >> 2, n),
                )
                assert produce(q, j, r, paired=False) == expected
                total += 1
                ell = 1 + 10 * j
                if gcd(5 * ell**2 - 4, (ell << (q // 2)) - 2) != 1:
                    assert not fmpz(n).is_prime()
                    singular += 1
                    continue
                checkpoint, final = produce(q, j, r, paired=True)
                assert (checkpoint, final) == expected
                prime = bool(fmpz(n).is_prime())
                assert verify(q, j, r, int(checkpoint)) == (final == n - 1) == prime
                passes += prime
                pairs += 1
    print(
        "Scalar, paired, singular, accepted checkpoints", total, pairs, singular, passes
    )
    assert (total, pairs, singular, passes) == (317, 313, 4, 3)


def boundaries():
    """Check the extreme signed inputs, including a nonunit g modulo N."""
    count = nonunit = 0
    for q in (350, 510):
        b = gmp.mpz(1) << q
        for j in (*range(64), 204, SIZE - 1):
            ell = 1 + 10 * j
            if gcd(5 * ell**2 - 4, (ell << (q // 2)) - 2) != 1:
                continue
            scalar, pair = Scalar(q, j), Gaussian(q, j)
            n = scalar.n
            assert n == pair.n and pair.h**2 + pair.l**2 == 5 * n
            root = pair.h * gmp.invert(pair.l, n) % n
            assert root * root % n == n - 1
            nonunit += gcd(pair.g, n) > 1
            for sign in (-1, 1):
                z = sign * (2 * b**2 - 1)
                square = scalar.square_run(z, 1)
                assert abs(square) < 2 * b**2 and scalar.decode(square) == z**2 % n
                x = sign * (2 * b - 1)
                for y in (x, -x, x // 2, gmp.mpz(0)):
                    expected = (x + y * root) % n
                    assert pair.decode((x, y)) == expected
                    square = pair.square_run((x, y), 1)
                    assert max(map(abs, square)) < 2 * b
                    assert pair.decode(square) == expected**2 % n
                    for direction in (-1, 1):
                        result = pair.adjust((x, y), direction)
                        assert max(map(abs, result)) < 2 * b
                        assert (
                            pair.decode(result) == expected * pow(2, direction, n) % n
                        )
                    count += 1
    print("Signed pair cases and labels with nonunit g", count, nonunit)
    assert nonunit


def benchmark(q, steps):
    """Median CPU microseconds per step on identical consecutive powers."""
    rng = Random(q)
    j = SIZE - 1
    pair = Gaussian(q, j)
    scalar = Scalar(q, j)
    xy = gmp.mpz(rng.getrandbits(q)), -gmp.mpz(rng.getrandbits(q))
    base = pair.decode(xy)
    power = 1 << steps
    n = scalar.n
    flint_base = fmpz(int(base))
    flint_n = fmpz(int(n))
    expected = gmp.powmod(base, power, n)

    def direct(z, modulus):
        for _ in range(steps):
            z = z * z % modulus
        return z

    tests = (
        (lambda: direct(flint_base, flint_n), int),
        (lambda: gmp.powmod(base, power, n), scalar.decode),
        (lambda: direct(base, n), scalar.decode),
        (lambda: scalar.square_run(base, steps), scalar.decode),
        (lambda: pair.square_run(xy, steps), pair.decode),
    )
    times = [[] for _ in tests]
    for trial in range(3):
        for i in range(len(tests)):
            index = (i + trial) % len(tests)
            run, decode = tests[index]
            start = process_time()
            value = run()
            times[index].append(1e6 * (process_time() - start) / steps)
            assert decode(value) == expected
    print(
        "Bits, steps, FLINT, powmod, direct, scalar, paired",
        n.bit_length(),
        steps,
        *(round(median(samples), 2) for samples in times),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    assert size_ok(Q, SIZE - 1) and supported(Q, SIZE - 1, ORDER_BITS)
    reduced()
    boundaries()
    for q, steps in ((4094, 128), (16382, 64), (65534, 32), (262142, 16), (1048574, 8)):
        benchmark(q, steps)
    print("CPU seconds", process_time() - start)
