from collections import defaultdict
from functools import cache
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz
from gmpy2 import mpz

from grid_inspector_union import ARCHIVE, VARIABLE, WEIGHTS, K

start = process_time()


@cache
def B(m):
    return prod(pow(mpz(2), i, m) - 1 for i in ARCHIVE) % m


def residues(vals, m):
    rows = [1]
    for a in vals:
        rows += [x * (a % m) % m for x in rows]
    return rows


def masks(q, e):
    m = q**e
    z = next(r for i in range(2, q) if pow(r := pow(i, (q - 1) // 8, q), 4, q) == q - 1)
    roots = [pow(z, i, q) for i in (1, 3, 5, 7)]
    if e == 2:
        roots = [r + q * ((-(r**4 + 1) // q) * pow(4 * r**3, -1, q) % q) for r in roots]
        assert all(pow(r, 4, m) == m - 1 for r in roots)
    base = 8 * B(m)
    low = defaultdict(list)
    for i, v in enumerate(residues(VARIABLE[:13], m)):
        low[base * v % m].append(i)
    high = residues([pow(r, -1, m) for r in VARIABLE[13:]], m)
    for i, v in enumerate(high):
        for r in roots:
            for j in low.get(r * v % m, ()):
                yield (i << 13) + j


def value(mask, m):
    t = mpz(8 * B(m))
    for i, r in enumerate(VARIABLE):
        if mask >> i & 1:
            t = t * mpz(r) % m
    return (1 + pow(t, 4, m)) % m


def screening(cut):
    live = np.ones(cut + 1, dtype=bool)
    for i in range(2, isqrt(cut) + 1):
        if live[i]:
            live[i * i :: i] = False
    primes = np.flatnonzero(live[17::8]) * 8 + 17

    def power(k):
        x = np.ones_like(primes)
        for bit in bin(k)[2:]:
            x = x * x % primes
            if bit == "1":
                x *= 2
        return x % primes

    base = np.full_like(primes, 8)
    for p in ARCHIVE:
        base = base * (power(p) - 1) % primes
    coeff = power(K)
    variables = []
    for i, w in enumerate(WEIGHTS):
        variables.append((1 + coeff * (w >> (2 * i))) % primes)
        coeff = 4 * coeff % primes
    return base, variables, primes


def survives(mask, base, variables, primes):
    x = base
    for i, r in enumerate(variables):
        if mask >> i & 1:
            x = x * r % primes
    return np.all((1 + (x * x % primes) ** 2) % primes)


def controls():
    samples = 0
    rejected = {d: 0 for d in (16, 32, 8192, 3, 9)}
    primes = 0
    for q in range(1, 1000, 2):
        if q % 3 == 0:
            continue
        n = 1 + 4096 * q**4
        divisors = [1]
        for p, e in fmpz(n).factor():
            divisors = [d * int(p) ** i for d in divisors for i in range(e + 1)]
        s = sum(d if d % 3 == 1 else -d for d in divisors)
        assert s % 16 == 0 and (s // 16) % 2 == sum(d % 48 == 25 for d in divisors) % 2
        assert (2 * s - (1 - n) * len(divisors)) % 9 == 0
        if q <= 17:
            m = (n - 1) // 4
            tri = {j * (j + 1) // 2 for j in range(isqrt(2 * m) + 1)}
            assert sum(m - j in tri for j in tri) == len(divisors)
        samples += 1
        primes += int(fmpz(n).is_prime())
        for d in rejected:
            rejected[d] += int((s + n - 1) % d != 0)
    print("Controls", samples, "prime", primes, "rejected", rejected)


def check(q, e, cut):
    assert fmpz(q).is_prime() and q % 8 == 1
    screen = screening(cut)
    alive = []
    cnt = 0
    for mask in masks(q, e):
        cnt += 1
        v = value(mask, q ** (e + 1))
        assert v % q**e == 0
        if v and survives(mask, *screen):
            alive.append(mask)
    print(
        "prime, exponent, cutoff, hits, survivors with exact valuation, masks",
        q,
        e,
        cut,
        cnt,
        len(alive),
        alive,
    )
    assert alive


if __name__ == "__main__":
    controls()
    check(4129, 2, 4096)
    q = next(p for j in range(257, 1000, 3) if fmpz(p := 1 + 8192 * j).is_prime())
    assert q % 3 == 2
    check(q, 1, 2**21)
    print("CPU seconds", round(process_time() - start, 3))
