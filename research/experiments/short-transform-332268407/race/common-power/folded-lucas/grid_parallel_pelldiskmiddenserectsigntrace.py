"""Cubic trace identities, coefficient checks and translated character experiments."""

from math import gcd

import numpy as np
from flint import fmpz, nmod_poly

from grid_parallel_pelldiskmiddenserectsign import A, D


def cyclic_coefficients(poly, n):
    entries = np.zeros(3 * n, dtype=np.int64)
    entries[: len(poly)] = [int(value) for value in poly]
    return entries.reshape(3, n).sum(axis=0)


def check(x, ell):
    n = x * x - x + 1
    g = 2 * ell
    prime = bool(fmpz(n).is_prime())
    assert gcd(n, g) == 1 and n % 257 not in (0, 129)
    if prime:
        assert pow(g, (n - 1) // 3, n) == x - 1
    indices = np.arange(n, dtype=np.int64)
    cubes = np.bincount(indices**3 % n, minlength=n)
    first = pow(g, -1, n) * indices % n
    second = pow(g, -1, n) * first % n
    linear = cubes + cubes[first] + cubes[second]
    units = np.gcd(indices, n) == 1
    assert np.all(linear[units] % 9 == (3 if prime else 0))
    assert bool(np.all(linear == 3)) == prime

    poly = nmod_poly(cubes.tolist(), 257)
    square = poly * poly
    a = cyclic_coefficients(square, n)
    result = a + a[first] + a[second]
    result[0] -= 6 * n
    assert bool(np.all((result - (3 * n - 6)) % 257 == 0)) == prime

    trace = x - 2 if x % 3 == 0 else -x - 1
    result = cyclic_coefficients(square * poly, n) - 3 * n * cubes
    result[0] -= n * trace
    assert bool(np.all((result - (n * n - 3 * n - trace)) % 257 == 0)) == prime
    return prime, n


def panel():
    cases = primes = entries = 0
    for ell in (5, 23, 41, 59, 113, 131, 149, 167, 239, 257):
        assert ell % 9 == 5 and fmpz(ell).is_prime()
        for x in range(ell - 1, 257, 2 * ell):
            if x % 3 == 2 or (x * x - x + 1) % 257 in (0, 129):
                continue
            prime, n = check(x, ell)
            cases += 1
            primes += prime
            entries += n
    assert (cases, primes, entries) == (30, 11, 709542)
    print("Reduced inputs, primes, coefficients per identity", cases, primes, entries)


def symbol_table(p):
    assert fmpz(p).is_prime()
    omega = 255 % p
    assert (omega * omega + omega + 1) % p == 0
    codes = {1: 0, omega: 1, omega * omega % p: 2, 0: 3}
    return np.array([codes[pow(x, (p - 1) // 3, p)] for x in range(p)], dtype=np.int32)


def translated():
    p, q = 97, 673
    n = p * q
    assert n == 256**2 - 256 + 1
    left, right = symbol_table(p), symbol_table(q)
    assert left[514 % p] == right[514 % q] == 2
    x = np.repeat(np.arange(1, p), q - 1)
    y = np.tile(np.arange(1, q), p - 1)
    scaled = left[x] == right[y]

    # Independent check of all 64,512 labels by direct enumeration.
    cubes = np.arange(n, dtype=np.int64) ** 3 % n
    counts = np.bincount(cubes, minlength=n)
    units = (x + ((y - x) * pow(p, -1, q) % q) * p) % n
    hits = sum(counts[units * pow(514, -j, n) % n] for j in range(3))
    assert np.array_equal(hits, 9 * scaled)

    def response(h):
        a = left[(x + h) % p]
        b = right[(y + h) % q]
        return np.where((a == 3) | (b == 3), 3, (a + b) % 3)

    history = response(0)
    advantage = []
    for j in range(6):
        total = np.bincount(history)
        successes = np.bincount(history[scaled], minlength=len(total))
        value = int(np.maximum(3 * successes - total, 0).sum())
        advantage.append(value)
        if j < 5:
            h = 1 + 4 * j + history % 4
            history = 4 * history + response(h)
    assert advantage == [0, 1276, 1823, 2673, 4130, 6252]
    print("Selection excess numerators for zero to five shifts", advantage)
    print("Common denominator", 3 * len(units))


def bound():
    assert pow(A, D, 257) == 256 and 6 * D == 6**8
    assert 403 * D == 112814208
    cutoff = 2**40
    error = (13 * 2**20 + 14) / (cutoff - 1)
    total = 3**13 * error**2 + 78 / (cutoff - 1)
    assert 2**20 / (cutoff - 1) < total < 0.000246
    print("Upper bound for thirteen adaptive shifts", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    panel()
    translated()
    bound()
