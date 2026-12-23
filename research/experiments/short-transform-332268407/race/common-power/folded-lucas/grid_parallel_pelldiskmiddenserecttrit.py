"""Exact signed ternary digits to recognize primes of the form 1+3t^2."""

from itertools import product
from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B


def sign(y):
    return (0, 1, 1, -1, -1)[y % 5]


def trit(y, j):
    power = 3**j
    return ((y + (power - 1) // 2) // power) % 3


def digits(ys, depth):
    return [sum(sign(y) * trit(y, j) for y in ys) % 3 for j in range(depth)]


def first_nonzero(values):
    return next((i for i, v in enumerate(values) if v), None)


def coordinates(t):
    """Enumerate positive ordinates. Verify rounded square roots by integer multiplication."""
    n = 1 + 3 * t * t
    out = []
    assert n < 2**61
    for start in range(4 if t % 4 == 0 else 2, t + 1, 4 * 65536):
        y = np.arange(start, min(start + 4 * 65536, t + 1), 4, dtype=np.int64)
        x2 = n - 3 * y * y
        x = np.rint(np.sqrt(x2)).astype(np.int64)
        out.extend(y[x * x == x2].tolist())
    assert out[-1] == t
    return out


def test_set(high, residue):
    items = []
    for t in range(12 if residue == 0 else 6, high + 1, 12):
        if t % 5 not in (2, 3):
            continue
        m = 1
        while 3 ** (6 * m + 3) <= 1 + 3 * t * t:
            m += 1
        if t % 3**m == 0:
            items.append((t, m))
    return items


def direct_controls(items, expected):
    start = process_time()
    results = [(t, m, coordinates(t)) for t, m in items]
    readings = [(len(ys), digits(ys, m)) for t, m, ys in results]
    middle = process_time()
    prime = [bool(fmpz(1 + 3 * t * t).is_prime()) for t, m in items]
    elapsed = process_time() - middle
    decision = [c % 6 == 1 and not any(values) for c, values in readings]
    assert decision == prime
    assert [c == 1 for c, values in readings] == prime
    counts = (
        len(prime),
        sum(prime),
        sum(c % 2 for c, _ in readings),
        sum(c % 6 in (1, 5) for c, _ in readings),
        sum(c % 6 == 1 for c, _ in readings),
    )
    assert counts == expected
    assert [c % 6 in (1, 5) and not any(values) for c, values in readings] == prime
    print(
        "Cases, primes, odd, unit, one mod 6, endpoint, CPU ms",
        *counts,
        sum(decision),
        round(1000 * (middle - start), 3),
        round(elapsed * 1000, 3),
    )
    for (t, m, ys), (c, values), truth in zip(results, readings, prime):
        if c % 6 in (1, 5) and not truth:
            print("alias", t, m, c, values)
            assert any(values)


def valuations(ys, limit):
    """One output bit per ordinary level, with the known ordinate removed."""
    mask = 0
    for y in ys[:-1]:
        depth = (y & -y).bit_length() - 1
        mask ^= 1 << (min(limit, depth) - 1)
    return mask


def binary_controls(high):
    cases = primes = odd = corrected = 0
    low = {}
    for t in range(4, high + 1, 4):
        if t % 5 not in (2, 3):
            continue
        n = 1 + 3 * t * t
        c = 2
        while 3 * 2 ** (6 * c - 4) <= n:
            c += 1
        if t % 2**c:
            continue
        cases += 1
        ys = coordinates(t)
        prime = bool(fmpz(n).is_prime())
        mask = valuations(ys, c)
        assert (mask == 0) == prime
        primes += prime
        odd += len(ys) % 2
        if len(ys) % 2 and not prime:
            d = (mask & -mask).bit_length()
            assert d < c
            low[d] = low.get(d, 0) + 1
            corrected += 1
    assert (cases, primes, odd, corrected, low) == (
        2730,
        349,
        378,
        29,
        {2: 26, 3: 2, 4: 1},
    )
    print(
        "Binary cases, primes, odd, corrected, by depth",
        cases,
        primes,
        odd,
        corrected,
        low,
    )


def limits():
    bits = 332_277_508
    ternary = 34_940_628
    binary = 55_380_000
    log3 = arb(3).log() / arb(2).log()
    assert A + 4 * (SIDE - 1) + (B + 4 * (SIDE - 1)) * log3 < bits - 1
    assert (6 * ternary - 3) * log3 < bits < (6 * ternary + 3) * log3
    assert bits < 6 * binary - 4 + log3
    assert ternary <= (B - 1) // 2 and binary <= A // 2
    assert 8_881_216 * 2**128 < 3**96 and SIDE**2 * 2**128 < 3**98
    print(
        "Binary levels, ternary levels, trit projection bound",
        binary,
        ternary,
        8_881_216 / 3**96,
    )


def packed_controls():
    """Ordinary theta products, then compare with all representations independently."""
    limit = 2**10
    K = (limit // 2) ** 2
    first = [0] * (K + 1)
    for r in range(-isqrt(K), isqrt(K) + 1):
        pos = r * (3 * r + 1)
        if pos <= K:
            first[pos] += 1
    second = [0] * (K + 1)
    for u in range(1, isqrt(K) + 1):
        second[u * u] = 1

    def multiply(weights, modulus):
        return nmod_poly(first, modulus).mul_low(nmod_poly(weights, modulus), K + 1)

    count = multiply(second, 6)
    values = []
    for j in range(5):
        for u in range(1, isqrt(K) + 1):
            second[u * u] = sign(2 * u) * trit(2 * u, j) % 3
        values.append(multiply(second, 3))
    checks = 0
    for t in range(2, limit + 1, 2):
        if t % 5 not in (2, 3):
            continue
        ys = coordinates(t)
        index = (t // 2) ** 2
        assert int(count[index]) == len(ys) % 6
        assert [int(product[index]) for product in values] == digits(ys, len(values))
        checks += 1
    assert checks == 205
    print("Coherent positions, count plus five trits", checks)


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - 3 * b * d, a * d + b * c


def power_aliases():
    """Construct p times a high even power of seven with a known primitive pair."""
    cases = [(1, 6, -1, 0), (2, 22, 1, 154), (3, 54, 1, 532), (4, 149, 1, 631)]
    for k, m, direction, j in cases:
        exponent = 2 * 3**k
        q = 7**exponent
        powers = [(1, 0)]
        for _ in range(exponent):
            powers.append(multiply(powers[-1], (-2, direction)))
        a, b = powers[-1]
        step = 4 * 3**m
        origin = b * pow(step * a, -1, q) % q
        t = step * (origin + j * q)
        n = 1 + 3 * t * t
        assert t % 5 in (2, 3) and n < 3 ** (6 * m + 3)
        p, rem = divmod(n, q)
        assert rem == 0 and p > 7 and fmpz(p).is_prime()
        pi = ((a + 3 * t * b) // q, (t * a - b) // q)
        assert multiply(pi, powers[-1]) == (1, t)
        assert pi[1] % 3 ** (k + 1) == 0 and pi[1] % 3 ** (k + 2)
        ys = []
        for r in range(exponent + 1):
            u, v = powers[r]
            x, y = multiply(multiply(pi, powers[exponent - r]), (u, -v))
            assert x * x + 3 * y * y == n
            ys.append(abs(y))
        ys.sort()
        assert len(set(ys)) == exponent + 1 == len(ys) and len(ys) % 6 == 1
        if k == 1:
            assert ys == coordinates(t)
        data = digits(ys, m)
        assert first_nonzero(data) == k + 1
        print(
            "k, depth, count, prime bits, first nonzero, trits",
            k,
            m,
            len(ys),
            p.bit_length(),
            first_nonzero(data),
            data[:7],
        )


def projection_controls():
    """Check every nonzero three-trit input against every five-trit seed."""
    alphabet = range(3)
    for vector in product(alphabet, repeat=3):
        if not any(vector):
            continue
        collisions = 0
        for seed in product(alphabet, repeat=5):
            output = [
                sum(seed[j + i] * v for j, v in enumerate(vector)) % 3 for i in range(3)
            ]
            collisions += not any(output)
        assert collisions == 9
    print(
        "Three-trit projection, 26 nonzero vectors, 9 collisions each among 243 seeds"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    limits()
    packed_controls()
    direct_controls(test_set(2**20, 0), (1458, 184, 207, 185, 184))
    direct_controls(test_set(2**20, 2), (1460, 186, 215, 186, 186))
    binary_controls(2**20)
    power_aliases()
    projection_controls()
