"""A fixed theta product for primitive representations on the smooth rectangle."""

from collections import Counter, defaultdict
from math import gcd, isqrt
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B


def product(limit, offset=1):
    """Join Laurent exponents from the two factors before selecting any labels."""
    height = 3 * (limit - 1) // 4
    table = defaultdict(list)
    for x in range(1, isqrt(limit) + 1, 2):
        if x % 3:
            for u in range(-isqrt(height), isqrt(height) + 1):
                # The second factor's Laurent exponents are multiples of twelve.
                if (x * u - offset) % 12 == 0:
                    table[x * u].append(((x * x - 1) // 24, u * u))
    counts = Counter()
    for w in range(1, isqrt(limit // 48) + 1):
        for v in range(-isqrt(height // 3), isqrt(height // 3) + 1):
            for X, Y in table.get(offset - 12 * w * v, ()):
                k = X + 2 * w * w
                if 24 * k + 1 <= limit and Y + 3 * v * v <= 18 * k:
                    counts[k] += 1
    return counts


def pairs(n):
    """Independent enumeration at a fixed norm."""
    for y in range(4, isqrt(n // 3) + 1, 4):
        square = n - 3 * y * y
        x = isqrt(square)
        if x * x == square:
            yield x, y


def panel():
    limit = 196_608
    labels = [n for n in range(73, limit + 1, 120) if not fmpz(n).is_perfect_power()]
    started = process_time()
    short = product(limit)
    elapsed = process_time() - started
    direct = []
    for _ in range(7):
        start = process_time()
        primes = [bool(fmpz(n).is_prime()) for n in labels]
        direct.append(process_time() - start)
    corrected = 0
    for n, prime in zip(labels, primes, strict=True):
        solutions = list(pairs(n))
        expected = sum(gcd(x, y) == 1 for x, y in solutions)
        assert short[(n - 1) // 24] == expected
        assert expected % 2 == prime
        corrected += len(solutions) % 2 != prime
    assert (len(labels), sum(primes), corrected) == (1638, 555, 46)
    whole = [n for n in range(25, limit + 1, 24) if not fmpz(n).is_perfect_power()]
    assert all(short[(n - 1) // 24] % 2 == fmpz(n).is_prime() for n in whole)
    print(
        "All non-powers, primes",
        len(whole),
        sum(short[(n - 1) // 24] % 2 for n in whole),
    )
    print(
        "Labels, primes, raw parity errors, theta and FLINT CPU s",
        len(labels),
        sum(primes),
        corrected,
        round(elapsed, 6),
        round(median(direct), 6),
    )
    checks = 0
    for offset in (0, 2, 3, 7, -11):
        values = product(12288, offset)
        for n in labels:
            if n > 12288:
                break
            if 4 * offset**2 > 3 * (n - 1):
                continue
            checks += 1
            count = 0
            for x, y in pairs(n):
                g = gcd(x, y)
                if offset % g == 0:
                    count += g
            assert values[(n - 1) // 24] == count
    print("Offset checks", checks)
    print("4753 coefficients", [(k, product(4753, k)[198]) for k in (0, 1, 7)])


FACTORS = (1, 2, 3, 4, 6, 8, 9)


def floor_sum(length, modulus, slope, intercept):
    """Sum floor((slope*i+intercept)/modulus) over 0 <= i < length."""
    total = 0
    while True:
        q, slope = divmod(slope, modulus)
        total += length * (length - 1) // 2 * q
        q, intercept = divmod(intercept, modulus)
        total += length * q
        length, intercept = divmod(slope * length + intercept, modulus)
        if length == 0:
            return total
        modulus, slope = slope, modulus


def box_count(t, x, y, factor):
    """Use two floor sums to cover the complete rectangle of inner-product probes."""
    modulus = 3 * t * factor
    radius = 3 * t // 2
    extent = t
    step = gcd(x, modulus)
    first = -extent + (pow(3 * y, -1, step) + extent) % step
    length = 1 + (extent - first) // step
    modulus //= step
    inverse = pow(x // step, -1, modulus)
    u = inverse * ((1 - 3 * y * first) // step)
    slope = -inverse * 3 * y
    return (
        length
        + floor_sum(length, modulus, slope, radius + u)
        + floor_sum(length, modulus, -slope, radius - u)
    )


def period_count(t, x, y, factor):
    """Count aliases in the ellipse one horizontal line at a time."""
    modulus = 3 * t * factor
    radius = 3 * t // 2
    extent = isqrt(radius * radius // 3)
    step = gcd(x, modulus)
    v0 = pow(3 * y, -1, step)
    v = np.arange(-extent + (v0 + extent) % step, extent + 1, step, dtype=np.int64)
    modulus //= step
    u = pow(x // step, -1, modulus) * ((1 - 3 * y * v) // step) % modulus
    limit = radius * radius - 3 * v * v
    width = np.sqrt(limit).astype(np.int64)
    assert np.all(width**2 <= limit) and np.all((width + 1) ** 2 > limit)
    return int(np.sum((width - u) // modulus + (width + u) // modulus + 1))


def small_periods(low, high, method):
    labels = [t for t in range(low, high, 12) if t % 5 in (2, 3)]
    start = process_time()
    classification = {t: bool(fmpz(1 + 3 * t * t).is_prime()) for t in labels}
    direct = process_time() - start
    start = process_time()
    left = Counter()
    remaining = []
    total = 0
    for t in labels:
        n = 1 + 3 * t * t
        representations = list(pairs(n))
        total += len(representations)
        assert 1 + 3 * t * t < 2**31
        live = True
        for factor in FACTORS:
            count = sum(method(t, x, y, factor) for x, y in representations)
            assert count % 2 or not classification[t]
            live &= bool(count % 2)
            left[factor] += live and not classification[t]
        if live and not classification[t]:
            remaining.append((t, n))
    elapsed = process_time() - start
    print(
        "Lower t, cases, primes, pairs, composites after each, theta and FLINT CPU s",
        low,
        len(labels),
        sum(classification.values()),
        total,
        [left[f] for f in FACTORS],
        round(elapsed, 6),
        round(direct, 6),
    )
    print("False positives", remaining)
    return len(labels), sum(classification.values()), len(remaining)


def folded():
    """Form every dot coefficient by direct enumeration and test cyclic aliases."""
    trials = Counter()
    examples = {}
    total = 0
    for t in range(4, 211, 4):
        if t % 5 not in (2, 3):
            continue
        n = 1 + 3 * t * t
        prime = bool(fmpz(n).is_prime())
        if fmpz(n).is_perfect_power():
            continue
        total += 1
        height = 3 * (n - 1) // 4
        bound = isqrt(height)
        axis = np.arange(-bound, bound + 1, dtype=np.int64)
        u, v = np.nonzero(axis[:, None] ** 2 + 3 * axis[None, :] ** 2 <= height)
        u -= bound
        v -= bound
        profile = np.zeros(2 * n + 1, dtype=np.int64)
        for x, y in pairs(n):
            profile += np.bincount(n + x * u + 3 * y * v, minlength=2 * n + 1)
        assert profile[n + 1] % 2 == prime
        for factor in FACTORS:
            period = 3 * t * factor
            assert profile[(n + 1) % period :: period].sum() == sum(
                period_count(t, x, y, factor) for x, y in pairs(n)
            )
        # Independent box check on the whole rectangle, with no floor sums.
        for x, y in pairs(n):
            dots = x * axis[:, None] + 3 * y * np.arange(-t, t + 1)
            for factor in FACTORS:
                assert np.count_nonzero(
                    (dots - 1) % (3 * t * factor) == 0
                ) == box_count(t, x, y, factor)
        for shrink in (1, 2, 3, 4, 6, 8, 12, 16):
            period = (n - 1) // shrink
            assert (n - 1) % shrink == 0
            value = int(profile[(n + 1) % period :: period].sum())
            if value != profile[n + 1]:
                trials[shrink, "count"] += 1
            if value % 2 != prime:
                trials[shrink, "bit"] += 1
                examples.setdefault(shrink, (n, int(profile[n + 1]), value))
    assert total == 21 and trials[1, "count"] == 0
    assert [trials[d, "bit"] for d in (2, 3, 4, 6, 8, 12, 16)] == [6, 8, 3, 6, 9, 7, 9]
    print("Fold checks", total)
    for shrink in (1, 2, 3, 4, 6, 8, 12, 16):
        print(
            "Divisor, counts changed, bits changed, example",
            shrink,
            trials[shrink, "count"],
            trials[shrink, "bit"],
            examples.get(shrink),
        )


def smooth():
    results = Counter()
    false = []
    for exp2 in range(2, 19):
        for exp3 in range(1, 12):
            if (exp2 + exp3) % 2 == 0:
                continue
            t = 2**exp2 * 3**exp3
            if t > 160000:
                continue
            n = 3 * t * t + 1
            prime = bool(fmpz(n).is_prime())
            residue = pow(5, (n - 1) // 6, n)
            assert prime == ((residue * residue - residue + 1) % n == 0)
            reps = list(pairs(n))
            results["labels"] += 1
            results["primes"] += prime
            live = True
            for factor in FACTORS:
                values = [box_count(t, x, y, factor) for x, y in reps]
                if factor == 1:
                    assert set(values) == {2 * t + 1}
                assert not prime or sum(values) % 2
                live &= bool(sum(values) % 2)
                results[factor] += live and not prime
                if factor == 1 and live and not prime:
                    false.append((t, n, fmpz(n).factor()))
    assert (results["labels"], results["primes"]) == (35, 7)
    assert [results[f] for f in FACTORS] == [1, 1, 0, 0, 0, 0, 0]
    print("Smooth", results, false)


def target():
    log2 = arb(2).log()
    log3 = arb(3).log() / log2
    first = A + B * log3
    last = first + 4 * (SIDE - 1) * (1 + log3)
    assert first > 332_192_812
    assert last < 332_277_507
    # Even after allowing a central band of 2^28 offsets in each direction.
    margin = first / 2 - 1 - 166_096_405
    assert margin > arb(1) / 4 and arb(2) ** margin > 1 + arb(2) ** -32
    assert 166_096_405 - 32 > 29
    assert (first - log3) / 2 - 2 > 166_096_403
    assert first - log3 - 1 > 332_192_810
    assert (last + log3) / 2 + 2 * log3 < 166_138_758
    print("Minimum, maximum log2 M", first.str(16), last.str(16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    target()
    panel()
    folded()
    smooth()
    print("Ellipse")
    assert small_periods(12, 3072, period_count) == (102, 24, 1)
    assert small_periods(3072, 6144, period_count) == (103, 25, 0)
    print("Box")
    assert small_periods(12, 3072, box_count) == (102, 24, 0)
    assert small_periods(3072, 6144, box_count) == (103, 25, 0)
    assert small_periods(6144, 24576, box_count) == (614, 104, 5)
