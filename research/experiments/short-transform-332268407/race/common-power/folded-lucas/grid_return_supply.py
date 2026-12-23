"""Offline check of the 360-step signed return on Proth candidates."""

from decimal import Decimal, localcontext
from math import expm1, gcd, isqrt, log, log1p, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz


M = 332_192_810
K = 360
H = (1 << K) - 1
BLOCKS = (5, 7, 11, 13, 17, 19, 31, 37, 41, 61, 73, 109, 151,
          181, 241, 331, 433, 631, 1321, 23311, 38737, 61681, 18837001,
          4562284561, 1579402941661, 79247505326224968612036218881)
FIRST = 719
LAST = 4096
YEAR = 365 * 86400


def products(blocks):
    choices = [1]
    for block in blocks:
        options = (1, 5, 25) if block == 5 else (1, block)
        choices = [value * factor for value in choices for factor in options]
    return choices


def make_grid():
    # The three choices at 5 and independent binary choices elsewhere
    # divide H. A block can be composite, but two blocks cannot overlap.
    covered = 1
    for block in BLOCKS:
        assert block > 1 and gcd(covered, block) == 1
        covered *= block ** (2 if block == 5 else 1)
    assert H == 27 * covered
    assert M % 2 == 0 and covered.bit_length() < M
    assert gcd(covered, 6) == 1 and 11 in BLOCKS
    rows = sorted(a for a in products(BLOCKS[:13]) if a % 3 == 1)
    cols = sorted(products(BLOCKS[13:]))
    assert all(b % 3 == 1 for b in cols)
    assert (len(set(rows)), len(set(cols))) == (6144, 8192)
    assert len(rows) * len(cols) == 3 * 2**24
    assert all(H % value == 0 for value in rows + cols)
    largest = rows[-1] * cols[-1]
    assert largest == covered // 5
    with localcontext() as context:
        context.prec = 45
        lower = M * Decimal(2).log10()
        upper = lower + Decimal(largest).log10()
        print("log10 of endpoints excluding +1", lower, upper)
    print("grid", len(rows), len(cols), len(rows) * len(cols), "max bits", largest.bit_length())
    return rows, cols


def primes_through(limit):
    return [q for q in range(2, limit + 1)
            if all(q % p for p in range(2, isqrt(q) + 1))]


def sieve(rows, cols, primes, masks):
    # A bit represents the intersection of one row and one column.
    # For a fixed row, only one column residue can be forbidden modulo q.
    bits = [1 << i for i in range(len(cols))]
    for q in primes:
        forbidden = [0] * q
        for bit, b in zip(bits, cols):
            forbidden[b % q] |= bit
        shift = -pow(2, M, q)
        for i, a in enumerate(rows):
            residue = shift * a % q
            if residue:
                masks[i] &= ~forbidden[pow(residue, -1, q)]
    return masks


def verify_masks(rows, cols, masks, primes):
    # Evaluate the actual congruence against the entire primorial at once.
    modulus = prod(primes)
    base = pow(2, M, modulus)
    tested = 0
    for i, a in enumerate(rows):
        for j in (0, (i * 719 + 53) % len(cols), len(cols) - 1):
            clear = gcd(1 + a * cols[j] * base, modulus) == 1
            assert clear == bool((masks[i] >> j) & 1)
            tested += 1
    return tested


def check_counterexample(rows, cols, masks):
    # This particular survivor has the full lag 360 but a much longer
    # period modulo q. The proof uses a prime chain, all below 2^31.
    i, j = 1850, 105
    assert (masks[i] >> j) & 1
    d = rows[i] * cols[j]
    assert d == 1934255625131953123 and H % d == 0
    assert next(t for t in range(1, K + 1) if pow(2, t, d) == 1) == K
    s = 332_966_099
    r = 2 * s + 1
    q = 2 * r + 1
    for n in (s, r, q):
        assert all(n % t for t in range(2, isqrt(n) + 1))
        assert fmpz(n).is_prime()
    assert pow(3, r, q) == pow(2, s, r) == 1
    assert s > M + K
    assert all((d * pow(2, M, t) + 1) % t for t in range(2, LAST + 1))
    for divisor in (5903, 6871, q):
        assert (d * pow(2, M, divisor) + 1) % divisor == 0
    print("counterexample multiplier, divisor and period", d, q, s)


def supply():
    rows, cols = make_grid()
    primes = primes_through(LAST)
    masks = [(1 << len(cols)) - 1] * len(rows)
    before = None
    for limit in (FIRST, LAST):
        group = [q for q in primes if q <= limit and (before is None or q > FIRST)]
        start = process_time()
        sieve(rows, cols, group, masks)
        elapsed = process_time() - start
        depths = [q for q in primes if q <= limit]
        checked = verify_masks(rows, cols, masks, depths)
        counts = [mask.bit_count() for mask in masks]
        survivors = sum(counts)
        print("limit, surviving, mask CPU seconds, direct checks", limit, survivors, elapsed, checked)
        if before is None:
            assert survivors == 19_207_355
            before = counts
            # Freeze the densest tenth, breaking ties by increasing row multiplier.
            chosen = sorted(range(len(rows)), key=lambda i: -counts[i])[:len(rows) // 10]
            continue
        retained = sum(counts[i] for i in chosen)
        possible = sum(before[i] for i in chosen)
        assert (survivors, retained, possible) == (15_251_426, 2_013_849, 2_535_972)
        print("high density vs others", retained, possible, retained / possible,
              survivors - retained, sum(before) - possible,
              (survivors - retained) / (sum(before) - possible))
    check_counterexample(rows, cols, masks)
    # An explicitly heuristic rough-integer comparison, treating all sizes
    # as 2^M. Actual labels are correlated and have special arithmetic form.
    rate = 1 / (M * log(2) * prod(1 - 1 / q for q in primes))
    odds = -expm1(survivors * log1p(-rate))
    print("screened heuristic 1 in, odds, median tests",
          1 / rate, odds, log(.5) / log1p(-rate))
    return rows, cols, survivors


def shared(moduli, m, k):
    modulus = prod(moduli, start=fmpz(1))
    first = pow(fmpz(3), 1 << (m - 1), modulus)
    delta = pow(first, 1 << k, modulus) + first
    return [delta % n == 0 for n in moduli]


def ordinary(moduli):
    return [pow(fmpz(3), (n - 1) // 2, n) == n - 1 for n in moduli]


def controls():
    prime_count = composite_count = 0
    tested = set()
    primes = set()
    # Exhaustive trial division on all small admissible d, including d=1.
    for k in (12, 24, K):
        for m in range(3, 14):
            divisors = [d for d in range(1, 1 << m, 2)
                        if ((1 << k) - 1) % d == 0 and (d << m) % 3 == 1]
            if not divisors:
                continue
            values = [1 + (d << m) for d in divisors]
            truth = [all(n % p for p in range(3, isqrt(n) + 1, 2)) for n in values]
            moduli = list(map(fmpz, values))
            assert shared(moduli, m, k) == ordinary(moduli) == truth
            for n, prime in zip(values, truth):
                assert (pow(3, ((1 << k) - 1) << (m - 1), n) == n - 1) == prime
                tested.add(n)
                if prime:
                    primes.add(n)
            prime_count += sum(truth)
            composite_count += len(values) - sum(truth)
    print("small comparisons, primes and composites", prime_count, composite_count)
    print("distinct inputs, primes", len(tested), len(primes))


def benchmark(rows, cols):
    labels = [rows[-1 - i] * cols[-1 - i] for i in range(8)]
    for m in (512, 2048):
        moduli = [fmpz(1 + (d << m)) for d in labels]
        expected = [bool(n.is_prime()) for n in moduli]
        for size in (1, 2, 4, 8):
            def grouped():
                answers = []
                for start in range(0, len(moduli), size):
                    answers.extend(shared(moduli[start:start + size], m, K))
                return answers

            times = []
            for run in (lambda: ordinary(moduli), grouped):
                samples = []
                for _ in range(5):
                    start = process_time()
                    result = run()
                    samples.append((process_time() - start) * 1000)
                    assert result == expected
                times.append(median(samples))
            print("m, group, ordinary ms, shared ms, ratio", m, size, *times, times[1] / times[0])


def bandwidth(survivors):
    # Restrict to one 16 GB register per batch and count a single dense
    # write per square. Even the lcm must contain this many bits per label.
    max_bits = 16_000_000_000 * 8
    delta_bits = (H // 27 // 5).bit_length()

    def joint_bits(size):
        return size * M - delta_bits * size * (size - 1) // 2

    limit = 1
    while joint_bits(limit + 1) <= max_bits:
        limit += 1
    # A larger group would contain a subset of limit+1 elements.
    per_input = joint_bits(limit) / limit
    steps = M - 1 + K
    seconds = per_input * steps / 8 / 320e9
    print("memory cap labels, bits per input, squares", limit, per_input, steps)
    print("single write hours per candidate, tests/year, years for survivors",
          seconds / 3600, YEAR / seconds, survivors * seconds / YEAR)


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    rows, cols, survivors = supply()
    bandwidth(survivors)
    benchmark(rows, cols)
