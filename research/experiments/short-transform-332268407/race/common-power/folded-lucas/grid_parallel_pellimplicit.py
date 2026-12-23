"""Two common series selecting primes on the ternary grid by small root orders."""

from math import comb, gcd, isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pellternary import S, T


def shifts(bound):
    while bound:
        yield bound
        bound //= 2


def common_series(bound, labels, width=None):
    """Use a single square over the integers or a dyadic cutoff modulo 2**width."""
    assert 2 * bound < min(labels) and max(labels) < (bound + 1) ** 2
    if width is None:
        powers = list(range(1, bound + 1)) * 2
        dtype = object
    else:
        assert width <= 16 and max(labels) < 1 << width
        powers = [d for k in shifts(bound) for d in range(1, k + 1)] * width
        dtype = np.int64
        assert len(powers) == (2 * bound - bound.bit_count()) * width
        assert sum(powers) * (1 << (2 * width)) < 2**63
    degree = len(powers)
    weight = sum(powers)
    numerator = np.zeros((degree + 1, weight + 1), dtype=dtype)
    numerator[0, 0] = 1
    high = 0
    for i, d in enumerate(powers, 1):
        # Overlapping views require the products at the preceding step.
        target = numerator[1 : i + 1, d : high + d + 1]
        target -= numerator[:i, : high + 1].copy()
        if width:
            target %= 1 << width
        high += d
    # Divide by 1-y. In the square version multiply by x-1.
    numerator = np.cumsum(numerator, axis=0)
    if width:
        numerator %= 1 << width
    else:
        numerator = np.pad(numerator, ((0, 0), (1, 0))) - np.pad(numerator, ((0, 0), (0, 1)))
        weight += 1
    # Divide every y-coefficient by the same x denominator.
    denominator = np.zeros(degree * max(labels) + 1, dtype=dtype)
    denominator[0] = 1
    for d in powers:
        for offset in range(d):
            v = denominator[offset::d]
            v[:] = np.cumsum(v)
            if width:
                v %= 1 << width
    padded = np.pad(denominator, (weight, 0))
    counts = {}
    for n in labels:
        total = 0
        for h, row in enumerate(numerator[:-1], 1):
            windows = padded[h * n : h * n + weight + 1]
            if width:
                total += int(row @ windows[::-1])
            else:
                total += sum(int(c) * int(v) for c, v in zip(row, windows[::-1], strict=True))
        counts[n] = n * total % (1 << width) if width else n * total
    print(
        "Shared series, labels, bound, width, y degree, x degree",
        len(labels),
        bound,
        width,
        degree,
        weight,
    )
    return counts


def cyclic_count(n, bound, width):
    """Independently multiply elementary symmetric polynomials in the cyclic ring."""
    modulus = 1 << width
    assert n * modulus**2 < 2**63
    rows = np.zeros((bound + 1, n), dtype=np.int64)
    rows[0, 0] = 1
    for a in range(1, n):
        rows[1:] -= np.roll(rows[:-1], a, axis=1)
        rows[1:] %= modulus

    def multiply(left, right):
        v = np.convolve(left, right)
        v[: n - 1] += v[n:]
        return v[:n] % modulus

    base = rows[0]
    for k in shifts(bound):
        base = multiply(base, rows[k])
    power = rows[0]
    for _ in range(width):
        power = multiply(power, base)
    return (n - n * int(power[0])) % modulus, int(base[1]) % 2


def direct(n, bound):
    """Literal group orders and the square sum grouped by order."""
    count = sum(n // gcd(n, i) <= bound for i in range(n))
    loss = 0
    for d in range(2, bound + 1):
        if n % d == 0:
            multiplicity = int(fmpz(d).euler_phi() - fmpz(d).moebius_mu())
            loss += multiplicity * (comb(n // d - 1, bound // d) ** 2 - 1)
    return count, loss


def controls():
    labels = sorted(
        1 + 2**s * 3**j for s in range(1, 7) for j in range(1, 6) if 32 < 1 + 2**s * 3**j < 256
    )
    counts = common_series(16, labels, 8)
    losses = common_series(16, labels)
    results = []
    for n, count in counts.items():
        actual, loss = direct(n, 16)
        assert count == actual == cyclic_count(n, 16, 8)[0]
        assert losses[n] == loss
        assert (count == 1) == (loss == 0) == bool(fmpz(n).is_prime())
        results.append((n, count, loss))
    print("Label, small order count and integer loss", results)
    # A one-bit variant is exact on squarefree inputs, but repeated factors can imitate primes.
    failures = []
    for n in range(3, 256, 2):
        bound = isqrt(n)
        counted, bit = cyclic_count(n, bound, 8)
        actual, loss = direct(n, bound)
        prime = bool(fmpz(n).is_prime())
        assert actual == counted
        assert (counted == 1) == (loss == 0) == prime
        if bit != prime:
            assert any(e > 1 for _, e in fmpz(n).factor())
            failures.append(n)
    assert failures == [45, 63, 75, 135, 147, 175, 189, 245]
    print("One-bit false positives among odd numbers below 256", failures)


def sizes():
    ctx.prec = 128
    bits = arb(S) + T * arb(3).log() / arb(2).log()
    h = int(bits.floor().unique_fmpz()) + 1
    assert bits < h - arb(1) / 2 and S > 1
    b = (h + 1) // 2
    width = b + (h + 17) // 18
    assert h == 438_557_964 and b == 219_278_982 and width == 243_643_314
    assert b + 1 < S and 2**28 < 2 * width - 1 < 2**29
    print("Full label bit bound, cutoff exponent and residue bits", h, b, width)
    print("Log2 diagonal row count, square", b + 1)
    print("Log2 diagonal row count, lifted, between", b + 28, b + 29)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    started = process_time()
    controls()
    sizes()
    print("CPU seconds", process_time() - started)
