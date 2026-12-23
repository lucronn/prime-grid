"""Recover the orientation at order four with small Jacobi symbols."""

from collections import Counter
from functools import cache
from math import gcd

import numpy as np
from flint import fmpz, fmpz_poly
from gmpy2 import jacobi, mpz

from grid_parallel_pelldiskmiddenserectsign import END, FIRST, INITIAL, ROWS, A, D, M
from grid_parallel_pelldiskmiddenserectsignbatch import ladder
from grid_parallel_pelldiskmiddenserectsigneighth import label


def seeds(bound):
    for q in range(1, bound + 1):
        for p in range(-bound, bound + 1):
            if gcd(p, q) != 1 or abs(p) == q:
                continue
            a = q * q - 2 * p * q
            b = q * q - p * p
            c = q * q - p * q + p * p
            g = gcd(a, b)
            if b < 0:
                a, b = -a, -b
            if a * b * (a + b):
                assert a * a - a * b + b * b == c * c
                yield a // g, b // g, c // g


@cache
def squarefree_primes(value):
    return tuple(int(p) for p, e in fmpz(abs(value)).factor() if e % 2)


def constant(p):
    if p == 2:
        return 1
    if M % (p - 1):
        return None
    x = pow(A, D, p)
    return int(jacobi(x * x - x + 1, p))


def catalogue():
    by_prime = {}
    for a, b, c in seeds(369):
        if max(abs(a), b, c) > 250000:
            continue
        variable = [r for r in squarefree_primes(a + b) if constant(r) != 1]
        if len(variable) != 1 or variable[0] > 2000:
            continue
        denominator = [r for r in squarefree_primes(b) if constant(r) != 1]
        if denominator not in ([], [257]):
            continue
        key = (1 if denominator else -1, variable[0])
        if key not in by_prime or c < by_prime[key][2]:
            by_prime[key] = (a, b, c)
    return by_prime


def reduce_coefficients(a, b, c):
    k = a + b + c
    g = gcd(k, b)
    r, u = b // g, k // g
    return r, u, u * u - 3 * r * r


def odd(n):
    return n // (n & -n)


@cache
def symbols(p):
    if p == 2:
        return np.ones(p, dtype=np.int8)
    powers = (pow(A * i**6, D, p) for i in range(p))
    return np.array([int(jacobi(x * x - x + 1, p)) for x in powers], dtype=np.int8)


def orientations(values, eps, seed):
    r, u, c = reduce_coefficients(*seed)
    assert r < 2**18 and abs(u) < 2**20
    out = np.full(len(values), eps * int(jacobi(c, odd(r))), dtype=np.int8)
    for p in squarefree_primes(r):
        out *= symbols(p)[values % p]
    for p in squarefree_primes(c):
        if p == 2:
            continue
        powers = (pow(A * i**6, D // 2, p) for i in range(p))
        table = np.array(
            [int(jacobi(r * (r * y * y - u * y + r), p)) for y in powers], dtype=np.int8
        )
        out *= table[values % p]
    assert np.all(out != 0)
    return int((out == 1).sum())


def grid():
    assert constant(257) == -1
    table = catalogue()
    cols = np.arange(FIRST, END, dtype=np.int32)
    cols = cols[cols % 257 != 0]
    covered = 0
    for eps in (-1, 1):
        selected = cols[(cols % 3 == 0) == (eps == 1)]
        values = (np.array(ROWS, dtype=np.int32)[:, None] * selected[None, :]).ravel()
        count = len(values)
        used = positive = 0
        for (sign, p), seed in sorted(table.items()):
            if sign != eps:
                continue
            take = symbols(p)[values % p] == -1
            if not take.any():
                continue
            used += 1
            positive += orientations(values[take], eps, seed)
            values = values[~take]
            if not len(values):
                break
        assert not len(values)
        results = (used, positive, count - positive)
        assert results == (
            (21, 2172041, 2167624) if eps == -1 else (22, 1085268, 1084020)
        )
        print("Twist sign, seeds used, plus and minus endpoints", eps, *results)
        covered += count
    assert covered == INITIAL


def endpoint(h, seed):
    a, b, c = seed
    n = mpz(label(h))
    y = h * h
    x = y * y
    eps = 1 if h % 3 == 0 else -1
    if jacobi(b, n) != -eps or jacobi(a + b, n) != -1 or gcd(c, n) != 1:
        return None
    s = (2 * y - y**3) % n
    assert s * s % n == 3
    r, u, C = reduce_coefficients(*seed)
    m = abs(r * x - u * y + r)
    delta = eps * jacobi(r, n) * jacobi(C, odd(m))
    assert delta == eps * jacobi(b * (a + b + c - b * s), n)
    top, bottom = ladder((mpz(a) % n, mpz(b)), x // 4, n)
    assert bottom and (top * (x - 1) - bottom * (delta * s - 1)) % n == 0
    return delta


def reduced():
    choices = sorted(set(seeds(34)), key=lambda x: (max(x), x))[:60]
    counts = Counter()
    primes = 0
    for h in range(2, 100, 2):
        if not fmpz(label(h)).is_prime():
            continue
        primes += 1
        for seed in choices:
            sign = endpoint(h, seed)
            if sign is not None:
                counts[sign] += 1
    assert primes == 15 and counts == {1: 141, -1: 143}
    print("Small primes, plus and minus endpoints", primes, counts[1], counts[-1])
    h = (7 << 15) ** 32
    n = label(h)
    assert pow(11, (n - 1) // 2, n) == n - 1
    assert gcd(n, pow(11, (n - 1) // 7, n) - 1) == 1
    assert endpoint(h, (3, 8, 7)) == -1
    print("Control prime bits", n.bit_length())


def lift():
    t = fmpz_poly([0, 1])
    relation = t**8 - t**4 + 1
    s = 2 * t**2 - t**6
    omega = t**4 - 1
    assert not (s**2 - 3) % relation
    for delta in (1, -1):
        product = delta * s * (delta * s - 1 + omega)
        assert not (product * (t**2 + delta) - 3 * t**6) % relation
        assert relation % (t**2 + delta) == 1
    assert 32 * 10382586 + 136 < 332242919


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    lift()
    reduced()
    grid()
