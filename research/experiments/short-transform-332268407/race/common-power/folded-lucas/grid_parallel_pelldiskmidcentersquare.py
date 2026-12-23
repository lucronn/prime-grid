"""Produce a centered-family checkpoint with a short signed polynomial reduction."""

from random import Random
from statistics import median
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz

from grid_parallel_pelldiskmidcenter import SIZE, Q, label
from grid_parallel_pelldiskmidcenterproof import ORDER_BITS, runs, supported, verify


class Scalar:
    """A signed representative modulo 25N, bounded in magnitude by 2^(2q+1)."""

    def __init__(self, q, j):
        c = (27 + 50 * j) ** 2 - 10
        if not 0 <= j < SIZE or q % 20 != 8 or q < 3 * c.bit_length() + 5:
            raise ValueError("Unsupported sparse reduction parameters")
        self.q = q
        self.c = gmp.mpz(c)
        self.width = 2 * q
        k = ((gmp.mpz(1) << q) + c) // 25
        self.n = (k << q) + 1

    def reduce_square(self, square):
        """Reduce 0 <= square < 4*2^(4q) by three short quotient digits."""
        high, low = gmp.f_divmod_2exp(square, self.width)
        top, middle = gmp.f_divmod_2exp(high, self.q)
        w = middle - self.c * top
        # The nonpositive remainder offsets the nonnegative low block.
        carry, rem = gmp.c_divmod_2exp(-self.c * w - 25 * top, self.q)
        return low + ((rem - self.c * carry) << self.q) - 25 * (w + carry)

    def square_run(self, value, steps):
        """Perform consecutive squarings, preserving the signed bound."""
        for _ in range(steps):
            value = self.reduce_square(value * value)
        return value

    def double(self, value):
        high, low = gmp.f_divmod_2exp(value << 1, self.width)
        return low - (self.c * high << self.q) - 25 * high


def produce(q, j, r):
    """Return canonical Python integers for the checkpoint and quartic residue."""
    if not supported(q, j, r):
        raise ValueError("Unsupported certificate parameters")
    ring = Scalar(q, j)
    value = gmp.mpz(4)
    for count in runs(q, j):
        value = ring.double(ring.square_run(value, count))
    value = ring.square_run(value, q - r - 1)
    checkpoint = int(value % ring.n)
    value = ring.square_run(value, r - 1)
    return checkpoint, int(value % ring.n)


def reduced():
    """Check all 80 checkpoint triples against direct powers and the FLINT verifier."""
    labels = checks = accepted = 0
    primes = []
    for q in (708, 1008, 1408, 1708, 1808, 2168):
        for j in (0, 1, 2, 16, 19):
            lengths = [
                r for r in range(q // 2 + 1, 6 * q // 11 + 2) if supported(q, j, r)
            ]
            if not lengths:
                continue
            labels += 1
            n = label(1 << (q // 2), j)
            assert n == Scalar(q, j).n
            final = gmp.powmod(2, 25 * (n - 1) // 4, n)
            if final == n - 1:
                primes.append((q, j))
            for r in lengths:
                checkpoint, residue = produce(q, j, r)
                exponent, rem = divmod(25 * (n - 1), 1 << (r + 1))
                assert not rem and checkpoint == gmp.powmod(2, exponent, n)
                assert final == residue
                decision = verify(q, j, r, checkpoint)
                assert decision == (residue == n - 1)
                checks += 1
                accepted += decision
    assert (labels, checks, accepted) == (22, 80, 14)
    assert primes == [(1708, 2), (1808, 16), (2168, 0)]
    print("Reduced labels, checkpoints, accepted", labels, checks, accepted)
    print("Accepted (q, j)", primes)


def boundaries():
    """Compare signed steps modulo the full 25N, including extreme inputs."""
    rng = Random(Q)
    checks = 0
    for q in (208, 408):
        block = gmp.mpz(1) << q
        limit = 2 * block**2
        for j in (0, 19, SIZE - 1):
            ring = Scalar(q, j)
            modulus = 25 * label(1 << (q // 2), j)
            assert modulus == 25 * ring.n
            extremes = (0, 1, block - 1, block, block + 1, limit // 2, limit - 1)
            randoms = [rng.getrandbits(2 * q + 1) for _ in range(16)]
            for x in (*extremes, *randoms):
                for sign in (-1, 1):
                    z = sign * gmp.mpz(x)
                    square = ring.square_run(z, 1)
                    double = ring.double(z)
                    assert abs(square) < limit and (square - z**2) % modulus == 0
                    assert abs(double) < limit and (double - 2 * z) % modulus == 0
                    checks += 1
            for z in (0, block**3 - 1, block**3, limit**2 - 1):
                value = ring.reduce_square(z)
                assert abs(value) < limit and (value - z) % modulus == 0
    print("Signed inputs checked", checks)


def benchmark(q, j, steps):
    """Time identical consecutive squarings from one deterministic residue."""
    ring = Scalar(q, j)
    n = label(1 << (q // 2), j)
    assert ring.n == n
    base = Random(q).randrange(n)
    flint_base, flint_n = fmpz(base), fmpz(n)
    gmp_base = gmp.mpz(base)
    expected = gmp.powmod(base, 1 << steps, n)

    def direct():
        value = flint_base
        for _ in range(steps):
            value = value * value % flint_n
        return value

    def sparse():
        return ring.square_run(gmp_base, steps)

    flint, folded = [], []
    tests = ((direct, flint), (sparse, folded))
    for trial in range(3):
        order = tests if trial % 2 == 0 else reversed(tests)
        for run, times in order:
            start = process_time()
            result = run()
            times.append(1e6 * (process_time() - start) / steps)
            assert int(result) % n == expected
    print(
        "Bits, j, steps, FLINT, signed, ratio",
        n.bit_length(),
        j,
        steps,
        round(median(flint), 2),
        round(median(folded), 2),
        round(median(flint) / median(folded), 2),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    assert supported(Q, SIZE - 1, ORDER_BITS)
    assert Q >= 3 * ((27 + 50 * (SIZE - 1)) ** 2 - 10).bit_length() + 5
    boundaries()
    reduced()
    for q, steps in ((4108, 128), (16388, 64), (65548, 32), (262148, 16), (1048588, 8)):
        benchmark(q, 19, steps)
    benchmark(1048588, SIZE - 1, 8)
    print("CPU seconds", process_time() - start)
