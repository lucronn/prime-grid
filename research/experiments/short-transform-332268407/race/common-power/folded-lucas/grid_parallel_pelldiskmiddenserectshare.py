"""Check additive and geometric interpolation of the rectangle's base signal."""

from math import comb, gcd, lcm, prod

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat, nmod_poly

from grid_parallel_pelldiskmiddenserectangle import expected, operands


def differences(values):
    """Newton coefficients of an integer-valued polynomial, reduced modulo five."""
    layer = np.array(values, dtype=np.int16) % 5
    result = []
    while len(layer):
        result.append(int(layer[0]))
        layer = np.diff(layer) % 5
    return result


def geometric_difference(order):
    """Difference at zero of the period-six generator mask."""
    x = nmod_poly([0, 1], 5)
    coefficients = (x - 1).pow_mod(order, x**6 - 1)
    return int(coefficients[1] + coefficients[5])


def panel(params, side):
    labels, full, count = expected(*params)
    primes = [p for p in labels if fmpz(p).is_prime()]
    modulus = prod(labels)
    assert prod(primes) == full and count == len(primes)

    def signal(base):
        one, two = operands(*params, modulus, seed=base)
        actual = gcd(one, two, modulus)
        control = prod(
            p
            for p in primes
            if base % p
            and pow(base, (p - 1) // 2, p) != 1
            and pow(base, (p - 1) // 3, p) != 1
        )
        assert actual == control
        return actual

    length = side**2
    values = [signal(base) % 5 for base in range(length)]
    assert length > 5**5
    assert values[0] == 1 and values[5**5] == full % 5
    coefficients = differences(values)
    assert coefficients[5**5] == (full - 1) % 5
    degree = max(i for i, v in enumerate(coefficients) if v)
    rank = nmod_mat(side, side, values, 5).rank()
    if count == 0:
        assert rank == 1 and degree == 0
    else:
        assert rank == side and degree >= length - 2
    print("Panel, primes, degree, rank", params, count, degree, rank)

    for v in (1, 2, 3, 5, 7, 23, 127, *primes):
        readings = [signal(v * 5**j) for j in range(6)]
        assert signal(v * 5**6) == readings[0]
        expected_product = full // gcd(v, full)
        assert lcm(*readings[:4]) == expected_product
        assert prod(readings) == expected_product**2
    for j in range(24):
        assert signal(5**j) == (full if gcd(j, 6) == 1 else 1)


def translated_windows():
    """Enumerate every translated five-base window at a reduced prime."""
    _, p, count = expected(16, 3, 1, 1)
    assert count == 1 and p == 1_769_473
    flags = np.zeros(p, dtype=np.uint8)
    left, right, step = 5, 5**5, 5**6
    for _ in range((p - 1) // 6):
        flags[left] = flags[right] = 1
        left = left * step % p
        right = right * step % p
    assert flags.sum() == (p - 1) // 3
    windows = flags.copy()
    for j in range(1, 5):
        windows |= np.roll(flags, -j) << j
    counts = np.bincount(windows, minlength=32)
    discrepancy = sum(
        abs(int(n) * 3**5 - p * 2 ** (5 - pattern.bit_count()))
        for pattern, n in enumerate(counts)
    )
    tv = discrepancy / (2 * p * 3**5)
    assert tv <= 5 / p + 5 * 3**5 / (2 * p**0.5)
    print("Five-base windows, total variation", p, tv)


def bounds():
    side = 8192
    length = side**2
    assert 5**11 < length < 5**12 and gcd(11, 6) == 1
    mask = [int(gcd(i, 6) == 1) for i in range(512)]
    assert differences(mask) == [geometric_difference(i) for i in range(len(mask))]
    last = [geometric_difference(length - j) for j in range(1, 7)]
    assert last[0] == 3
    print(
        "Consecutive bases, lower degree, geometric differences from end",
        length,
        5**11,
        last,
    )
    log2 = arb(2).log()
    assert 100_000_000 * arb(10).log() / log2 > 332_192_809
    # TV <= m/p + m*3^m/(2 sqrt(p)) < m*3^m/sqrt(p).
    error = 26 + length * arb(3).log() / log2 - arb(332_192_809) / 2
    assert error < -59_730_000
    rank = (arb(comb(side, 32)).log() + 32**2 * (arb(2) / 3).log()) / log2
    assert rank < arb("-300.5")
    assert (2**256 * 2**438) < 3**438
    print("Log2 TV bound, log2 rank term", error, rank)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    bounds()
    translated_windows()
    for params in (
        (6, 5, 2, 2),
        (4, 3, 1, 1),
        (4, 3, 3, 3),
        (6, 5, 4, 4),
        (12, 3, 3, 3),
    ):
        panel(params, 64)
