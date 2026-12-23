"""Check signed primitive additive sums and a shared-frequency precision bound."""

from fractions import Fraction
from math import factorial, isqrt, prod
from random import Random
from time import process_time

import numpy as np
from flint import fmpz, nmod_mat

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B

WEIGHTS = (315315, -105105, 35035, -9555, 1911, -245, 15)
SCALE = 360360
MODULUS = factorial(7) ** 2
LIVE = 5_560_602


def verify_coefficients():
    nodes = range(1, 8)
    for d, weight in enumerate(WEIGHTS, 1):
        lagrange = prod(Fraction(j * j, j * j - d * d) for j in nodes if j != d)
        assert Fraction(2 * d * weight, SCALE) == lagrange
    assert sum(d * abs(w) for d, w in enumerate(WEIGHTS, 1)) == 679980
    assert SCALE * MODULUS < 2**44
    assert factorial(6) ** 2 < LIVE < MODULUS
    assert A + B * 15849625007 // 10000000000 >= 332192812
    assert SIDE == 8192
    print("Scale, modulus, combined modulus", SCALE, MODULUS, SCALE * MODULUS)


def synthetic():
    rng = Random(20261220)
    targets = [0, 1, LIVE - 1, LIVE] + [rng.randrange(LIVE + 1) for _ in range(100)]
    modulus = SCALE * MODULUS
    for primes in targets:
        total = SCALE * primes
        remaining = LIVE - primes
        for _ in range(15):
            count = rng.randrange(remaining + 1)
            remaining -= count
            omega = rng.randrange(2, 332_277_508 // 28 + 1)
            total += count * sum(
                weight * (pow(d, omega, modulus) - pow(-d, omega, modulus))
                for d, weight in enumerate(WEIGHTS, 1)
            )
        # The unallocated entries stand for nonsquarefree labels.
        assert total % modulus == SCALE * primes
    print("Full-count synthetic masks", len(targets))


def primitive_sums(n):
    """Use all unit frequencies and check the rounded transform by orthogonality."""
    x = np.arange(n, dtype=np.int64)
    spectrum = np.fft.fft(np.gcd(x, n) == 1)
    rounded = np.rint(spectrum.real).astype(np.int64)
    assert np.max(np.abs(spectrum - rounded)) < 1e-6
    exact = np.zeros(n, dtype=np.int64)
    for divisor in range(1, isqrt(n) + 1):
        if n % divisor == 0:
            for step in {divisor, n // divisor}:
                exact[::step] += step * int(fmpz(n // step).moebius_mu())
    assert np.array_equal(exact, rounded)
    return rounded


def geometric(n):
    x = np.arange(n, dtype=np.int64)
    ramanujan = primitive_sums(n)
    falling = x.copy()
    positive, negative = [], []
    for d in range(1, 8):
        minus = int(ramanujan[1]) * np.count_nonzero(falling == 0)
        if n <= 193:
            # Evaluate the two-variable surface before summing out y.
            values = (falling[:, None] * x[None, :] - 1) % n
            assert int(ramanujan[values].sum()) == n * minus
        falling = falling * (x - d) % n
        numerator = int(ramanujan[falling].sum())
        assert numerator % n == 0
        positive.append(numerator // n)
        negative.append(minus)
    return positive, negative


def examples():
    grid = [
        1 + (3**b << a)
        for a in range(2, 19, 4)
        for b in range(1, 10, 4)
        if (3**b << a) < 2**20 and (1 + (3**b << a)) % 7
    ]
    labels = grid + [11**2, 11 * 13, 13**2, 11**2 * 13, 11 * 13 * 17, 11 * 13 * 17 * 19]
    start = process_time()
    results = [geometric(n) for n in labels]
    geometric_time = process_time() - start
    start = process_time()
    primes = [int(fmpz(n).is_prime()) for n in labels]
    proof_time = process_time() - start
    signals = []
    for n, prime, (positive, negative) in zip(labels, primes, results):
        omega = len(fmpz(n).factor())
        squarefree = int(fmpz(n).moebius_mu()) ** 2
        for d, (plus, minus) in enumerate(zip(positive, negative), 1):
            assert plus == squarefree * d**omega
            assert minus == squarefree * (-d) ** omega
        value = sum(w * (u - v) for w, u, v in zip(WEIGHTS, positive, negative))
        assert value % (SCALE * MODULUS) == SCALE * prime
        signals.append(value)
    for bits in range(1 << len(labels)):
        projected = sum(s for j, s in enumerate(signals) if bits >> j & 1)
        count = sum(p for j, p in enumerate(primes) if bits >> j & 1)
        assert projected % (SCALE * MODULUS) == SCALE * count
    print(
        "Grid, other labels, primes, masks",
        len(grid),
        len(labels) - len(grid),
        sum(primes),
        1 << len(labels),
    )
    print(
        "Visits, checked geometric and FLINT seconds",
        sum(labels),
        geometric_time,
        proof_time,
    )


def conjugate_rank(p):
    """Integer rows in the rational basis zeta, ..., zeta^(p-1), reduced modulo a prime."""
    x = np.arange(p, dtype=np.int64)
    falling = x.copy()
    frequencies = np.zeros(p, dtype=np.int64)
    for d, weight in enumerate(WEIGHTS, 1):
        falling = falling * (x - d) % p
        frequencies += weight * np.bincount(falling, minlength=p)
        frequencies[-1] -= p * weight * d
    frequencies -= int(frequencies[0])
    rows = [frequencies[h * x[1:] % p].tolist() for h in range(1, p)]
    assert all(sum(row) == -p * SCALE for row in rows)
    rank = nmod_mat(rows, 1000000007).rank()
    assert rank == p - 1
    print("Prime, exact conjugate rank", p, rank)


def cubic_check():
    from gmpy2 import jacobi

    tested = 0
    for n in range(7, 2500, 6):
        if any(q % 6 != 1 for q, _ in fmpz(n).factor()):
            continue
        terms = [jacobi(x**3 + 1, n) for x in range(n)]
        assert (sum(terms) - sum(bool(v) for v in terms)) % 4 == 0
        if n % 4 == 1 and not fmpz(n).is_perfect_power():
            assert sum(terms) % 4 == 2 * int(fmpz(n).is_prime())
        tested += 1
    print("Split cubic labels", tested)


if __name__ == "__main__":
    verify_coefficients()
    synthetic()
    examples()
    for prime in (13, 17, 97, 193):
        conjugate_rank(prime)
    cubic_check()
