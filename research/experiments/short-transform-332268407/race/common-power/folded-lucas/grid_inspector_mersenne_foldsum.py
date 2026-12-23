"""One finite-field product for exact counts across odd Mersenne exponents."""

import resource
from itertools import combinations
from math import isqrt
from time import process_time

import numpy as np

Q = (1 << 29) + (1 << 15) + 1


def quotient(n):
    assert n % Q
    return (pow(n, Q - 1, Q * Q) - 1) // Q % Q


def coverage():
    assert all(Q % d for d in range(2, isqrt(Q) + 1))
    assert pow(2, 58, Q) == Q - 1 and pow(2, 4, Q) != 1
    s = (pow(2, 116, Q * Q) - 1) // Q
    assert s == 131072
    bad = []
    for r in range(1, 116, 2):
        a = 2**r - 1
        k = quotient(a) * a * pow((a + 1) * s, -1, Q) % Q
        first = 116 * k + r
        assert quotient(pow(2, first, Q * Q) - 1) == 0
        bad.append(first)
    assert sorted(bad)[:3] == [1, 536903679, 536920065]
    print("first five zero exponents", sorted(bad)[:5])
    for p in (332192831, 332237683, 334424399, 435043069, 449999947, 500000117):
        r = p % 116
        k = p // 116
        a = 2**r - 1
        value = (quotient(a) - k * (a + 1) * s * pow(a, -1, Q)) % Q
        assert value == quotient(pow(2, p, Q * Q) - 1) and value
        print("p, weight and inverse", p, value % Q, pow(value, -1, Q))


def product(x, y):
    """Multiply both orders of each odd index pair, once on the diagonal."""
    n = len(x) - 1
    out = np.zeros_like(x)
    for d in range(1, isqrt(n) + 1, 2):
        if x[d] == 0 and y[d] == 0:
            continue
        row = out[d * d :: 2 * d]
        upper = n // d + 1
        if x is y:
            row += 2 * x[d] * x[d:upper:2]
        else:
            row += x[d] * y[d:upper:2] + y[d] * x[d:upper:2]
        row[0] -= x[d] * y[d]
        row %= Q
    return out


def chain(n, marked, restricted):
    z = np.zeros(n + 1, dtype=np.int64)
    if restricted:
        z[1::8] = 1
        z[7::8] = 1
    else:
        z[1::2] = 1
    marked = z * marked
    for j in range(1, 30):
        z = product(z, z)
        if j == 15:
            saved = z
    return product(product(z, saved), marked)


def inverse(n):
    """Invert the odd all-ones series by forward substitution."""
    mu = np.zeros(n + 1, dtype=np.int64)
    mu[1] = 1
    for d in range(1, n // 3 + 1, 2):
        if mu[d]:
            mu[3 * d :: 2 * d] -= mu[d]
    return mu % Q


def eratosthenes(n):
    prime = bytearray([1]) * (n + 1)
    prime[0] = prime[1] = 0
    for j in range(2, isqrt(n) + 1):
        if prime[j]:
            prime[j * j :: j] = bytes(len(prime[j * j :: j]))
    return prime


def ll(p):
    if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        return 0
    n = (1 << p) - 1
    s = 4
    for _ in range(p - 2):
        s = (s * s - 2) % n
    return int(s == 0)


def controls():
    n = (1 << 17) - 1
    start = process_time()
    marked = np.zeros(n + 1, dtype=np.int64)
    for i in range(1, n + 1, 2):
        marked[i] = quotient(i)
    mark_time = process_time() - start
    start = process_time()
    values = chain(n, marked, False)
    full_time = process_time() - start
    start = process_time()
    subset = chain(n, marked, True)
    sparse_time = process_time() - start
    start = process_time()
    alternate = product(inverse(n), marked)
    direct_time = process_time() - start
    assert np.array_equal(values, alternate)
    start = process_time()
    primes = eratosthenes(n)
    sieve_time = process_time() - start
    expected = np.zeros_like(values)
    powers = 0
    for r in range(3, n + 1, 2):
        if primes[r]:
            y = r
            while y <= n:
                powers += 1
                expected[y] = quotient(r) % Q
                y *= r
    assert np.array_equal(values, expected)
    exponents = range(3, 18, 2)
    targets = [(1 << p) - 1 for p in exponents]
    weights = [pow(quotient(m), -1, Q) for m in targets]
    start = process_time()
    for _ in range(1000):
        hits = [ll(p) for p in exponents]
    ll_time = (process_time() - start) / 1000
    for data in (values, subset):
        for k in range(len(targets) + 1):
            for mask in combinations(range(len(targets)), k):
                total = sum(int(data[targets[i]]) * weights[i] for i in mask) % Q
                assert total == sum(hits[i] for i in mask)
    print("indices, odd prime powers, masks per series", n, powers, 1 << len(targets))
    print("hits", hits)
    print(
        "CPU seconds, mark, all odd, restricted, direct, sieve, LL",
        mark_time,
        full_time,
        sparse_time,
        direct_time,
        sieve_time,
        ll_time,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    coverage()
    controls()
