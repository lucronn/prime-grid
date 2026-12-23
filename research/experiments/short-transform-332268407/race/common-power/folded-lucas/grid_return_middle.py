"""Select prime labels using the digit 1 in the ternary expansion of 1/n."""

from math import gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_return_blocks import BASE, RADIX, decode, weight
from grid_return_control import SURVIVORS
from grid_return_supply import M


def v2(value):
    return (value & -value).bit_length() - 1


def digit_read(n, m, bits):
    # The middle-digit numerator needs just one guard bit at a prime.
    mask = (1 << (bits + 1)) - 1
    x = 1
    length = numerator = 0
    while True:
        trit, x = divmod(3*x, n)
        numerator = (3*numerator + int(trit == 1)) & mask
        length += 1
        if x == 1:
            break
    assert numerator % 2 == 0
    v = v2(length) + 2 if length % 2 == 0 else 1
    shift = m + 2 - v
    if shift >= bits:
        return length, 0
    modulus = 1 << bits
    odd = (pow(3, length, modulus << v) - 1) >> v
    value = ((numerator // 2) << shift) * pow(odd, -1, modulus) % modulus
    return length, value


def degree(bits):
    # v2(s!) = s - popcount(s).
    return next(s for s in range(1, bits + 1) if 2*s - s.bit_count() >= bits)


def selector(bits):
    modulus = 1 << bits
    roots = tuple(2*j + 1 for j in range(degree(bits)))
    scale = pow(prod(roots), -1, modulus)

    def evaluate(x):
        return (1 - scale * prod(root - x for root in roots)) % modulus

    return evaluate


def binary_tag(i):
    return 1 + (weight(i) // BASE) * 2**24


def unpack(z):
    payload, count = divmod(z, 2**24)
    return decode(payload * BASE + count)


def checks():
    assert degree(24) == 14 and degree(126) == 64
    assert SURVIVORS < 2**24 and 2**24 * RADIX**4 < 2**126
    rng = Random(332192810)
    read = selector(126)
    for k in range(6):
        for _ in range(50):
            indices = sorted(rng.sample(range(SURVIVORS), k))
            total = sum(binary_tag(i) * read(2*rng.getrandbits(125) + 1) for i in indices)
            total += binary_tag(0) * read(0)
            assert unpack(total % 2**126) == (k, indices if k <= 4 else None)
    print("Binary tag samples", 300)
    for bits in range(1, 13):
        indicator = selector(bits)
        assert indicator(0) == 0
        assert all(indicator(x) == 1 for x in range(1, 2**bits, 2))

    trials = [0, 0]
    for m in (4, 6, 8, 10):
        for d in range(1, min(128, 1 << m), 6):
            n = 1 + (d << m)
            truth = int(fmpz(n).is_prime())
            assert truth == (pow(3, (n-1)//2, n) == n-1)
            length, value = digit_read(n, m, 126)
            assert value % 2 == truth
            if truth:
                assert v2(length) == m and read(value) == 1
            else:
                assert v2(length) < m and value % 2**(m-v2(length)) == 0
            trials[truth] += 1
    print("Digit parity, composites and primes", *trials)


def benchmark():
    m = 8
    numbers = [1 + (d << m) for d in (1, 7, 13, 91)]
    pick = selector(4)

    def digits():
        return sum((1 << i) * pick(digit_read(n, m, 4)[1]) for i, n in enumerate(numbers))

    def direct():
        return sum((1 << i) for i, n in enumerate(numbers) if pow(3, (n-1)//2, n) == n-1)

    timings = {digits: [], direct: []}
    for attempt in range(6):
        for method in (timings if attempt % 2 else reversed(timings)):
            rounds = 2 if method == digits else 1000
            start = process_time()
            for _ in range(rounds):
                result = method()
                assert result == 13
            timings[method].append((process_time() - start) / rounds)
    elapsed, ref = median(timings[digits]), median(timings[direct])
    print("Four-label digit and direct CPU microseconds, ratio", elapsed*1e6, ref*1e6, elapsed/ref)


def denominator_levels(n, m):
    # Exact rational check using one literal period then reducing.
    x, numerator, length = 1, 0, 0
    while True:
        trit, x = divmod(3*x, n)
        numerator = 3 * numerator + int(trit == 1)
        length += 1
        if x == 1:
            break
    denominator = 3**length - 1
    denominator //= gcd(numerator, denominator)
    assert v2(denominator) == m + 1
    assert gcd(n, denominator) == 1
    odd = denominator >> (m + 1)
    levels = []
    for k in range(m - 2):
        order = m - 1 - k
        step = length >> (k + 1)
        # Test for a component with the exact two-part using the powers
        # 3^(step/2) and 3^step on the odd denominator.
        if gcd(pow(3, step, odd) - 1, odd) != gcd(pow(3, step // 2, odd) - 1, odd):
            levels.append(order)
    print("Prime, L, denominator bits, observed levels", n, length, denominator.bit_length(), levels)
    return levels


def large_bounds():
    # Compute only the sizes in the proof. All log estimates round outward.
    assert M == 332_192_810 and M // 2 > 110_731_055
    assert 3*110_731_055 > M + 353 and M - 110_731_054 > 126
    assert (1 - arb.pi()**2/81) / 3 > arb(1)/4
    assert 1 + (M+353)*arb(2).log() < 2**28
    height = 18000
    for k in range(15):
        d = 1 << k
        assert (height + k)*d < M
        # Bound the error of a discrete Fejer convolution in
        # mean on the subgroup, quadrature, then the subgroup Gauss bound.
        assert 3 + k + 353 + 15 + 28 - height < -17002
        assert 3 + k + 15 - height < -17002
        # Cauchy-Schwarz bounds the l1 norm by sqrt(2 * 2^height).
        assert (height+1)*d + 354 - M < -2*17002
    threshold = arb(10).log() * 99_999_999 / arb(2).log()
    assert M - 4 < threshold < M - 3
    print("Ternary denominator minimum bit length", 16*M - 118)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    ctx.threads = 1
    checks()
    benchmark()
    assert denominator_levels(17, 4) == [3]
    for n, m in [(113, 4), (449, 6), (257, 8), (3329, 8), (13313, 10)]:
        assert denominator_levels(n, m) == list(range(m-1, 1, -1))
    large_bounds()
