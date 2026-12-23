"""Check additive sextic histograms against the prime prediction at every frequency."""

from itertools import product
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import jacobi, powmod, primorial

from grid_parallel_pelldiskmiddenserectangle import A, B

# Each entry supplies the field moduli explicitly for a direct CRT character table.
PANELS = (
    (6, (109,)),
    (12, (433,)),
    (18, (7, 139)),
    (24, (7, 13, 19)),
    (72, (103, 151)),
)


def symbols(t, primes):
    """Encode the six units by 0,...,5, and the zero symbol by 6."""
    n = 1 + 3 * t * t
    assert n == prod(primes) and len(set(primes)) == len(primes)
    assert all(fmpz(p).is_prime() for p in primes)
    assert bool(fmpz(n).is_prime()) == (len(primes) == 1)
    values = np.zeros(n, dtype=np.int64)
    places = np.arange(n, dtype=np.int64)
    for p in primes:
        omega = (3 * t - 1) * pow(2, -1, p) % p
        assert omega != 1 and pow(omega, 3, p) == 1
        cubic = [1, omega, omega**2 % p]
        local = [0]
        for x in range(1, p):
            a = cubic.index(pow(x, (p - 1) // 3, p))
            sign = pow(x, (p - 1) // 2, p)
            local.append(a if (-1) ** a % p == sign else a + 3)
        values += np.array(local)[places % p]
    values %= 6
    values[np.gcd(places, n) > 1] = 6
    return values


def tables(values):
    """Direct counts for tuples summing to one, including every zero pattern."""
    n = len(values)
    places = np.arange(n)
    opposite = values[(1 - places) % n]
    pair = np.bincount(7 * values + opposite, minlength=49)
    yield pair.reshape(7, 7)
    if n > 2000:
        return
    # For each h, count pairs at h and append singles or pairs at 1-h.
    pairs = np.zeros((n, 49), dtype=np.int64)
    for h in range(n):
        pairs[h] = np.bincount(7 * values + values[(h - places) % n], minlength=49)
    assert np.array_equal(pair, pairs[1])
    single = np.eye(7, dtype=np.int64)[opposite]
    yield (pairs.T @ single).reshape((7,) * 3)
    yield (pairs.T @ pairs[(1 - places) % n]).reshape((7,) * 4)


def transform(counts):
    """Exact integer transform in the basis 1, delta, scaled by 2^k."""
    index = np.outer(np.arange(6), np.arange(6)) % 6
    real = np.zeros((7, 7), dtype=np.int64)
    imag = np.zeros_like(real)
    real[:6, :6] = np.array([2, 1, -1, -2, -1, 1])[index]
    imag[:6, :6] = np.array([0, 1, 1, 0, -1, -1])[index]
    real[6, 6] = 2
    a, b = counts, np.zeros_like(counts)
    for _ in range(counts.ndim):
        u, v = a.reshape(-1, 7), b.reshape(-1, 7)
        a = (real @ u.T - 3 * (imag @ v.T)).reshape(counts.shape)
        b = (real @ v.T + imag @ u.T).reshape(counts.shape)
    return a, b


# Formal monomials for G_j, in order sign, exponent of pi, n, G2 and G3.
GAUSS = (
    (-1, 0, 0, 0, 0),
    (-1, 1, 0, -1, 1),
    (1, 0, 0, 1, 0),
    (1, 0, 0, 0, 1),
    (1, 0, 1, -1, 0),
    (-1, -1, 0, 1, 1),
)


def prediction(frequencies, t):
    """Evaluate the prime formula without extracting complex radicals."""
    if all(f in (0, 6) for f in frequencies):
        raise ValueError("The constant part measures the mask of nonunits")
    chars = [f % 6 for f in frequencies]
    total = sum(chars) % 6
    divisor = GAUSS[total] if total else (-1, 0, 1, 0, 0)
    sign = divisor[0] * prod(GAUSS[j][0] for j in chars) * (-1) ** frequencies.count(6)
    pi, norm, gauss2, gauss3 = (
        sum(GAUSS[j][i] for j in chars) - divisor[i] for i in range(1, 5)
    )
    assert gauss2 % 3 == gauss3 % 2 == 0
    pi += gauss2 // 3
    norm += gauss2 // 3 + gauss3 // 2
    if (gauss2 // 3) % 2:
        sign = -sign
    norm += min(0, pi)
    assert norm >= 0
    a, b = sign * (1 + 3 * t * t) ** norm, 0
    y = t if pi >= 0 else -t
    for _ in range(abs(pi)):
        a, b = a - 3 * y * b, b + y * a
    return a, b


def distance(counts):
    """Total variation from uniform symbols given the same nonunit flags."""
    k = counts.ndim
    numerator = 0
    for nonunits in product((False, True), repeat=k):
        block = counts[tuple(6 if flag else slice(6) for flag in nonunits)]
        scaled = abs(block * block.size - block.sum()).sum()
        numerator += int(scaled) * (6 ** sum(nonunits))
    return numerator / (2 * 6**k * int(counts.sum()))


def check(t, primes):
    values = symbols(t, primes)
    n = len(values)
    for counts in tables(values):
        k = counts.ndim
        assert counts.sum() == n ** (k - 1)
        units = prod(((p - 1) ** k - (-1) ** k) // p for p in primes)
        assert counts[(slice(6),) * k].sum() == units
        real, imag = transform(counts)
        relative = (-1) ** ((len(primes) - 1) * (k - 1))
        matches = 0
        for freq in product(range(7), repeat=k):
            if all(f in (0, 6) for f in freq):
                continue
            a, b = prediction(freq, t)
            expected = (a << k, b << k)
            observed = (int(real[freq]), int(imag[freq]))
            matches += int(observed == expected)
            assert observed == (relative * expected[0], relative * expected[1])
        tested = 7**k - 2**k
        assert matches == (tested if relative == 1 else 0)
        tv = distance(counts)
        assert tv <= 0.5 * (1 + 6**0.5) ** k * n ** (-(k - 1) / 2)
        print(
            "Label, arity, unit tuples, matches, tested, TV",
            n,
            k,
            units,
            matches,
            tested,
            round(tv, 9),
        )


def early_quadratic():
    """Use only x=2,...,65 of the ordinary two-term Jacobi correlation."""
    wheel = int(primorial(4096))
    for lo in (5, 165):
        scores = [[], []]
        for b in range(lo, lo + 160, 4):
            for a in range(6, 326, 4):
                if gcd(a, b) > 1 or (a % 3 == 0) == (b % 3 == 0):
                    continue
                n = 1 + (3**b << a)
                if gcd(n, wheel) != 1:
                    continue
                z = powmod(5, (n - 1) // 6, n)
                prime = (z * z - z + 1) % n == 0
                assert bool(fmpz(n).is_probable_prime()) == prime
                score = sum(int(jacobi(x * (1 - x), n)) for x in range(2, 66))
                scores[int(prime)].append(score)
        composite, prime = scores
        wins = sum(2 * (x < y) + (x == y) for x in prime for y in composite)
        comparisons = 2 * len(prime) * len(composite)
        print(
            "First b, primes, composites, twice wins, twice pairs, AUC",
            lo,
            len(prime),
            len(composite),
            wins,
            comparisons,
            wins / comparisons,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 100
    assert A + B * arb(3).log() / arb(2).log() > 332192812
    assert (1 + arb(6).sqrt()) ** 2 / 2 < 6
    start = process_time()
    for sample in PANELS:
        check(*sample)
    early_quadratic()
    print("CPU seconds", process_time() - start)
