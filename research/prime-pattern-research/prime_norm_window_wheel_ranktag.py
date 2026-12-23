"""Exact small rank-tag controls. No physical bit tables are built."""

from collections import defaultdict
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, prod


def label(t):
    return 72 * t + 17


def horizontal(x):
    return 9 * (4 * x + 1)**2


def vertical(z):
    return 8 * (9 * z - 1)**2


def norm(x, z):
    return 2 * x * x + x + 9 * z * z - 2 * z


def local_tables(primes):
    squares, masks = {}, {}
    for p in primes:
        squares[p] = {x * x % p for x in range(p)}
        t, bits = 0, 0
        for x in range((p + 1) // 2):
            bits |= 1 << t
            t = (t + 2 * x + 1) % p
        assert bits == sum(1 << i for i in squares[p])
        masks[p] = bits
    return squares, masks


def rank_bits(intercept, slope, scale, n, p, tables):
    squares, masks = tables
    full = (1 << n) - 1
    if slope % p == 0:
        good = intercept * pow(scale, -1, p) % p in squares[p]
        return full * good, full * good
    offset = intercept * pow(slope, -1, p) % p
    cyclic = masks[p] | (masks[p] << p)
    row = (cyclic >> offset) & full
    if slope * pow(scale, -1, p) % p in squares[p]:
        return row, row
    wrong = full ^ row
    return wrong | ((1 << (-offset % p)) & full), wrong


def square_site(label_value, known, scale):
    quotient, rem = divmod(label_value - known, scale)
    if rem or quotient < 0:
        return False
    root = isqrt(quotient)
    modulus = 9 if scale == 8 else 4
    return root * root == quotient and root % modulus in (1, modulus - 1)


def small_lines():
    primes, wheel, n = (7, 11), 5, 4
    period, base, dyadic = prod(primes), 9, 2
    c = next(c for c in range(wheel) if label(base + dyadic * c) % wheel)
    tables = local_tables(primes)
    end = base + dyadic * wheel * period
    points = defaultdict(list)
    for x in range(-isqrt(end), isqrt(end) + 1):
        for z in range(-isqrt(end), isqrt(end) + 1):
            t = norm(x, z)
            if base <= t < end and (t - base - dyadic * c) % (dyadic * wheel) == 0:
                points[(t - base) // (dyadic * wheel)].append((x, z))
    labels = [label(base + dyadic * (c + wheel * j)) for j in range(period)]
    checks = errors = zero_slopes = real_ties = wraps = 0
    accepted = [j for j, value in enumerate(labels) if gcd(value, period) == 1]
    assert len(accepted) == prod(p - 1 for p in primes)
    for y, pairs in points.items():
        for x, z in pairs:
            for known, scale in ((horizontal(x), 8), (vertical(z), 9)):
                expected = [all((value - known) * pow(scale, -1, p) % p in tables[0][p]
                                for p in primes) for value in labels]
                actual = [square_site(value, known, scale) for value in labels]
                assert actual[y]
                for i in range(n):
                    wrong_totals = [0] * n
                    for w in range(period):
                        v = (y - i * w) % period
                        slope = 72 * dyadic * wheel * w
                        bits = faulty = (1 << n) - 1
                        for p in primes:
                            row, bad = rank_bits(labels[v] - known, slope, scale, n, p, tables)
                            bits &= row
                            faulty &= bad
                            zero_slopes += int(slope % p == 0)
                        ranks = [(v + j * w) % period for j in range(n)]
                        direct = sum(int(expected[r]) << j for j, r in enumerate(ranks))
                        assert bits == direct and (bits >> i) & 1
                        recovered = [j for j, r in enumerate(ranks)
                                     if bits & (1 << j) and square_site(labels[r], known, scale)]
                        assert recovered == [j for j, r in enumerate(ranks) if actual[r]]
                        for j in range(n):
                            wrong_totals[j] += (bits >> j) & 1
                        checks += 1
                        errors += int(bits != faulty)
                        real_ties += int(len(recovered) > 1)
                        wraps += int(v + (n - 1) * w >= period)
                    for j, count in enumerate(wrong_totals):
                        assert count == (period if i == j else prod((p + 1) // 2 for p in primes))
    assert min(checks, errors, zero_slopes, real_ties, wraps) > 0
    print("decoder checks, lost-zero errors, flat rows, real ties, wraps",
          checks, errors, zero_slopes, real_ties, wraps)
    comparisons = 0
    for index in range(-9, 10):
        for known, scale in ((horizontal(index), 8), (vertical(index), 9)):
            good = {j for j in accepted
                    if all((labels[j] - known) * pow(scale, -1, p) % p in tables[0][p]
                           for p in primes)}
            size = len(good)
            hits = pairs = union = 0
            for v in range(period):
                for w in range(period):
                    count = sum((v + i * w) % period in good for i in range(n))
                    hits += count
                    pairs += comb(count, 2)
                    union += int(count > 0)
            assert hits == n * period * size
            assert pairs == comb(n, 2) * size**2
            assert hits - pairs <= union <= hits
            comparisons += 1
    print("union comparisons", comparisons)


def shifted_control():
    tests = wrong = 0
    for p in (13, 17, 19, 23, 29, 31):
        squares = {i * i % p for i in range(p)}
        for delta in range(1, p):
            count = sum((i * i + delta) % p in squares for i in range(p))
            sign = 1 if (-delta % p) in squares else -1
            assert count == (p + sign) // 2
            wrong += int(count != (p - sign) // 2)
            tests += 1
    assert tests == wrong
    print("shift counts and opposite-sign errors", tests, wrong)
    primes, step, n, base, dyadic = (13, 17), 385, 4, 9, 2
    tables = local_tables(primes)
    bound = isqrt(base + n * step * dyadic) + 1
    checks = 0
    for x in range(-bound, bound + 1):
        for z in range(-bound, bound + 1):
            t = norm(x, z)
            slot, rem = divmod(t - base, dyadic)
            i, seed = divmod(slot, step)
            if rem or not 0 <= i < n or gcd(label(t), step) != 1:
                continue
            for known, scale, other in ((horizontal(x), 8, 9 * z - 1),
                                        (vertical(z), 9, 4 * x + 1)):
                start = label(base + dyadic * seed)
                slope = 72 * dyadic * step
                for p in primes:
                    row, _ = rank_bits(start - known, slope, scale, n, p, tables)
                    for j in range(n):
                        shifted = (other**2 + slope * (j - i) * pow(scale, -1, p)) % p
                        assert bool(row & (1 << j)) == (shifted in tables[0][p])
                        checks += 1
    print("fixed-stride tag comparisons", checks)


def next_primes(lower, count):
    result = []
    candidate = lower + 1
    while len(result) < count:
        if all(candidate % factor for factor in range(3, isqrt(candidate) + 1, 2)):
            result.append(candidate)
        candidate += 2
    return result


def prices():
    n = 2**18
    ratio = Fraction(2**25 + 1, 2**26)
    for count in (122, 123):
        error = 2 * 2**24 * (n - 1) * ratio**count
        assert (error < Fraction(1, 2**80)) == (count == 123)
        print("tests, ambiguity in units of 2^-80", count, float(error * 2**80))
    extra = 2 * (n - 1) * ratio**16 / (1 - ratio)
    assert extra < 16
    assert 2**67 * n * ratio**166 < Fraction(1, 2**80)
    count, total = 3982565, 4602886202985299
    x = Fraction(total, 2**56)
    y = Fraction(total + count, 2**56) * (1 + Fraction(1, 2**25))
    lower = sum(x**j / factorial(j) for j in range(9))
    upper = sum(y**j / factorial(j) for j in range(9)) + 2 * y**9 / factorial(9)
    assert Fraction(2459224128, 10000) < n / upper < n / lower < Fraction(2459224133, 10000)
    print("fixed versus cyclic factor before overlaps", float(n / upper), float(n / lower))
    for lower in (2**25, 105250000):
        primes = next_primes(lower, 123)
        assert primes[-1] < lower + 4096
        table_bytes = sum((p + 7) // 8 for p in primes[:16])
        insertions = sum((p + 1) // 2 for p in primes[:16])
        print("cutoff, first prime, last prime, table bytes, square insertions, product bits",
              lower, primes[0], primes[-1], table_bytes, insertions, prod(primes).bit_length())
    print("expected extra tests", float(extra))


if __name__ == "__main__":
    small_lines()
    shifted_control()
    prices()
