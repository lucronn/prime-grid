"""One base for a pool of 1 + 2^s 3^j labels and the cost of common rational residues."""

from collections import Counter
from hashlib import sha256
from math import gcd, prod
from statistics import median
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pellternary import DEEP_LIMIT, S, T, model, screen

BASE = 2275
H = 52_258_292
YEAR_BITS = 8 * 320_000_000_000 * 365 * 86_400
# Each pair gives a divisor of a position in the frozen 262,144-screened prefix.
ONES = (
    (746497, 26988),
    (1179649, 552136),
    (1492993, 238728),
)
NONTRIVIAL = (270271, 593)


def check_characters():
    assert S % 24 == 4 and 2 * T <= S
    assert pow(2, 24, 455) == pow(3, 12, 455) == 1
    for j in range(12):
        n = 1 + pow(2, S, 455) * pow(3, j, 455)
        if j in (1, 2, 6, 7, 10):
            assert gcd(n, 35) > 1
        elif j in (4, 8):
            assert gmp.jacobi(n, 5) == -1 and gmp.jacobi(n, 91) == 1
        else:
            assert gmp.jacobi(n, 91) == -1

    assert pow(2, 12, 91) == pow(3, 6, 91) == 1
    for j, expected in ((4, (2, 2, 0)), (8, (3, 0, 1))):
        y = pow(2, S // 2, 91) * pow(3, j // 2, 91) % 91
        # Compute (1 + i*y)^12 in F_7[i] and the split cubic powers at 13.
        a, b = 1, 0
        for _ in range(12):
            a, b = (a - y * b) % 7, (y * a + b) % 7
        inert = [(1, 0), (0, 1), (6, 0), (0, 6)].index((a, b))
        exponents = [inert]
        for root in (5, 8):
            value = pow(1 + root * y, 3, 13)
            exponents.append([pow(root, i, 13) for i in range(4)].index(value))
        assert tuple(exponents) == expected and sum(exponents) % 4 == 0
        print("j mod 12, y mod 91, quartic exponents", j, y, exponents)


def labels(s):
    return [(j, gmp.mpz(3**j << s) + 1) for j in range(1, s // 2 + 1)]


def check_seeds():
    candidates = list(range(1, BASE + 1))
    counts = Counter()
    classes = set()
    for s in range(28, 485, 24):
        for j, n in labels(s):
            if gcd(n, BASE) > 1:
                assert not fmpz(int(n)).is_prime()
                continue
            y = gmp.powmod(BASE, (n - 1) // 4, n)
            quarter = y == n - 1
            half = y * y % n == n - 1
            assert bool(fmpz(int(n)).is_prime()) == (quarter or half)
            if not (quarter or half):
                counts["composite"] += 1
                continue
            classes.add(j % 12)
            assert quarter == (j % 12 in (4, 8))
            counts["quarter" if quarter else "half"] += 1
            if len(candidates) > 1:
                before = candidates
                candidates = [g for g in candidates if gmp.powmod(g, (n - 1) // 4, n) != 1]
                if len(candidates) == 1:
                    assert (s, j, before) == (340, 53, [1561, BASE])
                    print("Unique after prime number", counts["quarter"] + counts["half"])
    assert classes == {0, 3, 4, 5, 8, 9, 11} and candidates == [BASE]
    assert counts == {"composite": 1436, "half": 27, "quarter": 7}
    print("Reduced labels coprime to 455", counts.total(), dict(counts))


def half_base(j):
    return 91 if j % 2 else 5


def direct(row):
    return prod(n for j, n in row if gmp.powmod(half_base(j), (n - 1) // 2, n) == n - 1)


def shared(modulus, exponent):
    y = gmp.powmod(BASE, exponent, modulus)
    return gmp.gcd(modulus, (y + 1) * (y * y % modulus + 1))


def split(pools, exponent):
    return prod(gmp.gcd(m, gmp.powmod(g, 2 * exponent, m) + 1) for g, m in pools if m > 1)


def compare():
    total = 0
    for s in range(28, 173, 24):
        row = [(j, n) for j, n in labels(s) if gcd(n, BASE) == 1]
        modulus = prod(n for _, n in row)
        assert all(gmp.jacobi(half_base(j), n) == -1 for j, n in row)
        pools = [(g, prod(n for j, n in row if half_base(j) == g)) for g in (5, 91)]
        exponent = gmp.mpz(3 ** (s // 2)) << (s - 2)
        hits = [(j, n) for j, n in row if fmpz(int(n)).is_prime()]
        expected = prod(n for _, n in hits)
        assert ((expected - 1) >> s) % (1 << s) == sum(3**j for j, _ in hits)
        assert shared(modulus, 5 * exponent) == expected
        assert shared(modulus, 3 * exponent) == expected
        times = []
        for fn, args in (
            (direct, (row,)),
            (split, (pools, exponent)),
            (shared, (modulus, exponent)),
        ):
            runs = []
            for _ in range(3):
                start = process_time()
                result = fn(*args)
                runs.append(process_time() - start)
                assert result == expected
            times.append(round(median(runs) * 1e6, 2))
        print("s, size, primes, direct/split/common CPU us", s, len(row), len(hits), times)
        total += len(row)
    assert total == 196


def height_bound(live):
    # Rebuild the integer prefix cost independently of the probability calculation.
    j = np.flatnonzero(live[:H]) + 1
    assert j[-1] == H and len(j) == 8_043_589
    log3 = arb(3).log() / arb(2).log()
    p, q = 630_138_897, 397_573_379
    assert gcd(p, q) == 1 and T < q and T * p < 2**63
    assert abs(log3 - arb(p) / q) * q * H < 1
    floors = S + (j * p) // q
    assert int(floors.sum()) == 3_005_148_013_033_991 + len(j)
    # A suffix gives a stronger LCM bound because the overlap penalty is quadratic.
    start = 17_000_001
    index = int(np.searchsorted(j, start))
    bits = int(floors[index:].sum())
    span = H - start
    print("Suffix size, bit sum, span", len(j) - index, bits, span)
    lower = bits - span * (span + 1) // 2 * log3
    limit = int(lower.floor().unique_fmpz()) - 1
    print("log2 LCM exceeds", lower)
    print(
        "Dense decimal TB and final squaring write-years", lower / 8e12, lower * (S - 2) / YEAR_BITS
    )

    for prime, index in (*ONES, NONTRIVIAL):
        assert index <= H and live[index - 1] and fmpz(prime).is_prime()
        assert (1 + pow(2, S, prime) * pow(3, index, prime)) % prime == 0
    for prime, _ in ONES:
        assert pow(BASE, (1 << 17) * 3**12, prime) == 1
    prime, _ = NONTRIVIAL
    assert prime - 1 == 54 * 5005 and gcd(5005, 6) == 1
    assert pow(BASE, 54, prime) == 254854
    lower_height = prod(prime for prime, _ in ONES).bit_length() - 2
    window = 0
    while lower_height << window < limit:
        window += 1
    count = S - 2 - 17 + 1
    min_bits = (count - window + 1) * limit // (window + 1)
    print(
        "Height floor, window, peak TB, rational write-years",
        lower_height,
        window,
        limit / (3 * 8e12),
        min_bits / YEAR_BITS,
    )
    assert min_bits > 90 * YEAR_BITS
    # A degree d with s-bit coefficients has height below (d + 1)*s + 1.
    peak_degree = (limit - 3) // (3 * S)
    assert peak_degree == 1_119_313
    print("Minimum peak polynomial degree for s-bit coefficients", peak_degree)
    return limit


def extra_strikes(live):
    """Extend the known divisibility witnesses to repeated positions after pricing the pool."""
    before = int(live.sum())
    strides = (23_328, 589_824, 746_496, 12_870, 31_104, 1_062_882)
    pairs = (*ONES, NONTRIVIAL, (1990657, 21188), (8503057, 5972772))
    for (prime, j), period in zip(pairs, strides, strict=True):
        assert fmpz(prime).is_prime() and pow(3, period, prime) == 1
        assert (pow(2, S, prime) * pow(3, j, prime) + 1) % prime == 0
        assert all(pow(3, period // int(q), prime) != 1 for q, _ in fmpz(period).factor())
        line = live[(j - 1) % period :: period]
        additions = np.flatnonzero(line) * period + (j - 1) % period + 1
        scale = pow(2, S, prime)
        assert all(scale * pow(3, int(i), prime) % prime == prime - 1 for i in additions)
        print("Extra divisor, period, new exclusions", prime, period, len(additions))
        line[:] = False
    assert int(live.sum()) == 10_324_926
    digest = sha256(np.packbits(live, bitorder="little")).hexdigest()
    assert digest == "7f4170925ee7ccb8f04da72c06704985cf6b499985850c314fb1b0b9f8613f6e"
    print("Remaining after extra progressions", int(live.sum()))
    return before - int(live.sum())


def successful_pool(limit, removed):
    # A hit prevents residues 0, 1 and -1 up to and including the step before A/4.
    max_bits = 438_557_964
    assert S + T * arb(3).log() / arb(2).log() < max_bits
    lower = limit - removed * max_bits
    window = (lower - 1).bit_length()
    count = S - 2
    years = (count - window + 1) * lower / ((window + 1) * YEAR_BITS)
    assert window == 50 and years > 89.8
    print(
        "After extra strikes, minimum decimal TB and rational write-years if successful",
        lower / 8e12,
        years,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    check_characters()
    check_seeds()
    compare()
    survivors = screen(DEEP_LIMIT)
    model(survivors, DEEP_LIMIT)
    full_limit = height_bound(survivors)
    removed = extra_strikes(survivors)
    successful_pool(full_limit, removed)
