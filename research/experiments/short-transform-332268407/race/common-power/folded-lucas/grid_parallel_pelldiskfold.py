"""Check the disk parity decoder and short projections of the full-size coordinate sum."""

from collections import Counter, defaultdict
from math import isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np
from flint import ctx, fmpz, fq_default_ctx

from grid_parallel_pellconstant import tree
from grid_parallel_pelldisk import (
    RADIUS_BITS,
    SHIFT,
    D,
    M,
    T,
    build_z,
    gap_primes,
    heights,
    verify_boundary,
)
from grid_parallel_pelldiskquarter import controls, quarter
from grid_parallel_pellproject import decode, encode, word
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes

P = (1 << 33) - 1


def check_field(field):
    alpha = field.gen()
    assert sum(int(bit) << i for i, bit in enumerate(field.modulus().coeffs())) == 8589950281
    assert P == 7 * 23 * 89 * 599479 and P > T
    for p in (7, 23, 89, 599479):
        assert fmpz(p).is_prime() and alpha ** (P // p) != 1
    assert alpha**P == 1
    assert (RADIUS_BITS - 12 - 15) % 132 == 0 and (M - 4) % 33 == 20
    assert pow(2, RADIUS_BITS - 12, 4 * 15 * P * 2**15) == (1 + 3 * 15 * P) * 2**15
    assert [x for x in range(120) if x * x % 240 == 1] == [1, 31, 41, 49, 71, 79, 89, 119]
    assert [y for y in range(60) if y * y % 240 == 16] == [4, 16, 44, 56]


def small_join(m, k, bits, d, field):
    """Sweep horizontal strips once. Only nonempty x buckets need field arithmetic."""
    q = 1 << m
    modulus = q // 16
    constant = (k + q - 17) // 240
    assert 240 * constant == k + q - 17
    g = 1 << ((m + bits) // 2)
    width = g // d
    alpha = field.gen()
    buckets = defaultdict(list)
    total = [field.zero() for _ in range(3)]
    pairs = Counter()
    limit = 0
    for row, height in reversed(list(enumerate(heights(d)))):
        for x in range(limit, height * width):
            if x * x % 240 == 1:
                a = (x * x - 1) // 240
                buckets[a % modulus].append(a)
        limit = height * width
        for y in range(row * width, (row + 1) * width, 4):
            if y * y % 240 != 16:
                continue
            b = (y * y - 16) // 240
            for a in buckets.get((constant - b) % modulus, ()):
                t, rem = divmod(a + b - constant, modulus)
                assert rem == 0 and 0 <= t < ((1 << bits) + 13) // 15
                pairs[t] += 1
                for s, j in enumerate((1, 3, 5)):
                    total[s] += alpha ** (j * a % P) * alpha ** (j * b % P)
    return pairs, tuple(v * alpha ** (-j * constant % P) for j, v in zip((1, 3, 5), total))


def direct_count(n):
    result = 0
    for x in range(1, isqrt(n) + 1, 2):
        y = isqrt(n - x * x)
        result += y > 0 and y * y == n - x * x
    return result


def reduced(field):
    distinct = set()
    primes = set()
    false = set()
    histogram = Counter()
    join_time = 0
    direct_time = 0
    for bits, d in ((6, 8), (8, 64)):
        h = 1 << bits
        count = (h + 13) // 15
        top = max((i + 1) ** 2 + v * v for i, v in enumerate(heights(d)))
        cap = (h * top + d * d - 1) // (d * d)
        assert (cap + 13) // 15 == count + 1
        for m in (16, 20, 24, 28):
            q = 1 << m
            shift = (m + bits) // 2 + 1
            tags = {field.gen() ** (t * pow(2, m - 4, P) % P): t for t in range(count)}
            for z in range(0, 1 << (m - shift), 15):
                k = 1 + (z << shift)
                boundary = k + (1 + 15 * count) * q
                if any(k + (1 + 15 * t) * q in distinct for t in range(count)):
                    continue
                if not any(
                    p > cap and p % 4 == 3 and boundary % p == 0 and boundary % (p * p)
                    for p in small_primes(5000)
                ):
                    continue
                start = process_time()
                pairs, readings = small_join(m, k, bits, d, field)
                join_time += process_time() - start
                expected = set()
                for tag, t in tags.items():
                    n = k + (1 + 15 * t) * q
                    assert n not in distinct
                    distinct.add(n)
                    assert pairs[t] == direct_count(n)
                    marked = pairs[t] % 2
                    start = process_time()
                    prime = bool(fmpz(n).is_prime())
                    direct_time += process_time() - start
                    assert prime == (pow(3, (n - 1) // 2, n) == n - 1)
                    if prime:
                        assert marked
                        primes.add(n)
                    elif marked:
                        false.add(n)
                    if marked:
                        expected.add(tag)
                assert encode(expected, field) == readings
                if len(expected) <= 3:
                    assert set(decode(readings, field)) == expected
                histogram[len(expected)] += 1
    print("Grids by number of marks", dict(sorted(histogram.items())))
    print("Distinct integers, primes, extra marks", len(distinct), len(primes), len(false))
    print("Join and direct primality CPU seconds", join_time, direct_time)
    assert histogram == {0: 6, 1: 5, 2: 5, 3: 1, 4: 1}
    assert (len(distinct), len(primes), len(false)) == (114, 20, 2)


def check_prefixes():
    """A complete period in a smaller binary field checks the quarter-shift formula."""
    field = fq_default_ctx(2, 3, "a")
    alpha = field.gen()
    order = 7
    modulus = 16
    width = 32
    large = width * (1 << 12)
    unit = width * 15 * order
    assert (large - width) % (4 * unit) == 3 * unit
    for residue in (1, 16):
        stops = {unit, 2 * unit, 4 * unit}
        for i in range(33):
            stops.update((i * width, (i * large) % (4 * unit)))
        sums = np.zeros((modulus, 3), np.uint64)
        prefixes = {}
        signed = [np.zeros_like(sums), np.zeros_like(sums)]
        partial = {}
        weights = np.array(
            [[word(alpha ** (a * j)) for j in (1, 3, 5)] for a in range(order)], np.uint64
        )
        for x in range(4 * unit + 1):
            if x in stops:
                prefixes[x] = sums.copy()
                partial[x] = [row.copy() for row in signed]
            if x * x % 240 != residue:
                continue
            a = (x * x - residue) // 240
            sums[a % modulus] ^= weights[a % order]
            signed[int(x % 4 == 3)][a % modulus] ^= weights[a % order]
        assert not np.any(prefixes[4 * unit]) and not np.any(prefixes[2 * unit])
        for i in range(33):
            if residue == 16:
                formula = prefixes[i * width]
            else:
                left, right = partial[i * width]
                formula = np.roll(left, 4 * i, axis=0) ^ np.roll(right, -4 * i, axis=0)
                if i % 2:
                    formula ^= np.roll(prefixes[unit], 8 if i % 4 == 1 else 0, axis=0)
            assert np.array_equal(formula, prefixes[(i * large) % (4 * unit)])
    print("Quarter-period control checked 66 prefixes")


def collision():
    """Same shortened readings through depth 76, different exact prime signals."""
    q = 1 << 124
    u, v = 6923, 11681211532139275
    step = 15 << 66
    assert v - u == (P * 83) << 14
    for offset, witnesses in ((u, [467, 653, 7, 0, 113]), (v, [659, 5981, 7, 139, 19])):
        k = 1 + step * offset
        assert 0 < k < q and (k + 76 * q) % 83 == 0 and (k + 76 * q) % 83**2
        for t, p in enumerate(witnesses):
            n = k + (1 + 15 * t) * q
            if p:
                assert (
                    fmpz(p).is_prime()
                    and n % p == 0
                    and n % (p * p)
                    and isqrt(n // p) ** 2 != n // p
                )
            else:
                assert fmpz(n).is_prime() and pow(3, (n - 1) // 2, n) == n - 1
                print("Sole prime on first grid", n)
    assert step * (v - u) == 240 * (1 << 76) * P * 83


def full_collision(z):
    primes = gap_primes()
    levels = tree(primes)
    period = levels[-1][0]
    extra = 617693
    other = z + ((7 * 15 * P * period) << extra)
    verify_boundary(other, primes, levels)
    assert other.bit_length() == 2097150 and SHIFT + extra - 4 == 330713345

    def residue(w, p):
        return (1 + w * pow(2, SHIFT, p) + 61 * pow(2, M, p)) % p

    assert residue(z, 11) == 1 and residue(other, 121) == 22
    print(
        "Second full grid, common depths and t=4 residue mod 121",
        SHIFT + extra - 4,
        residue(other, 121),
    )


def check_readings(field, exe, results, c):
    assert results == [
        (1212081523, 2264396576, 5684161631),
        (4864713022, 2160920077, 1085451072),
        (2375356551, 7091925275, 2722528200),
    ]

    def memberships(words):
        args = ["rtk", "proxy", exe, *map(str, words)]
        return int(run(args, capture_output=True, check=True).stdout)

    assert memberships([1, 2, word(field.gen() ** (T - 1))]) == 3
    for depth, vals in enumerate(results, 12):
        readings = []
        for j, v in zip((1, 3, 5), vals):
            assert 0 <= v <= P
            value = field([(v >> i) & 1 for i in range(33)])
            readings.append(value * field.gen() ** (-c * j % P))
        print("Depth, raw words, corrected words", depth, vals, list(map(word, readings)))
        try:
            roots = decode(tuple(readings), field)
        except ValueError:
            assert depth in (12, 13)
            print("Inconsistent with at most three marks")
        else:
            assert depth == 14 and len(roots) == 3
            # Undo the common Frobenius on the label tags before checking membership.
            hits = memberships([word(tag ** (1 << 13)) for tag in roots])
            assert hits == 0
            print("Decoded tag words, grid members", sorted(map(word, roots)), hits)


def full(field):
    z = build_z()
    full_collision(z)
    c = (int(z % P) * pow(2, SHIFT, P) + pow(2, M, P) - 16) * pow(240, -1, P) % P
    assert c == 7327660829 and (4369 * 15 + 1) % (1 << 14) == 0
    assert D == 4096 and RADIUS_BITS - 12 == 166096407
    controls()
    start = process_time()
    prefix = quarter(field)
    print("Quarter CPU seconds", process_time() - start)
    assert prefix[0].tolist() == [298784345, 8487793791, 8010607238]
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskfold")
        start = perf_counter()
        output = run(["rtk", "proxy", exe], input=prefix.tobytes(), capture_output=True, check=True)
        print("Compressed sweep seconds", perf_counter() - start)
        results = [tuple(map(int, line.split())) for line in output.stdout.splitlines()]
        check_readings(field, exe, results, c)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the joins")
    ctx.threads = 1
    field = fq_default_ctx(2, 33, "a")
    check_field(field)
    check_prefixes()
    reduced(field)
    collision()
    full(field)
