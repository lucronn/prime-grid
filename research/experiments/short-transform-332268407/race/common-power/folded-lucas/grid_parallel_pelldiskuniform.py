"""Check a uniform lower bound for the disk parity on screened digit strings."""

from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_pelldisk import M, T, prime_segments
from sieve import prime_stats

TAG_COUNT = 2_000_050
LOW_BITS = 220_000_000
MIN_SCALES = 48


def constants():
    """Check size, prime-density and CRT inequalities without building giant products."""
    log_x = M * arb(2).log()
    assert 2**27 < log_x < log_x + arb(2).log() < 2**28
    assert 99_999_999 < log_x / arb(10).log()
    assert (log_x + arb(2).log()) / arb(10).log() < 100_000_000
    target = (7 - 15 * T * pow(2, M, 49)) % 49
    assert target == 37
    modulus = 240 * 49
    assert modulus == 11760 and gcd(target, 49) == gcd(17, 240) == 1
    phi = sum(gcd(i, modulus) == 1 for i in range(modulus))
    assert phi == 2688
    # BMOR Theorem 1.2 at X and 2X with c_theta <= 1/160.
    assert 1 / arb(phi) - 3 / (160 * log_x) > arb(2) ** -13
    assert arb(2) ** -41 - arb(2) ** -MIN_SCALES > arb(2) ** -42

    counts = [prime_stats(x)[0] for x in (T, 1 << 26, 1 << 25)]
    assert counts == [4_205_683, 3_957_809, 2_063_689]
    # Bound the odd primorial by the full primorial and charge one extra 7.
    primorial_bits = 27 * counts[0] - counts[1] - counts[2] + 3
    assert primorial_bits == 107_531_946
    assert primorial_bits + 56 * TAG_COUNT < LOW_BITS
    assert 56 * TAG_COUNT < M - LOW_BITS
    assert TAG_COUNT - 42 - 2 - 1 > 2_000_000
    assert LOW_BITS < M and 15 * T == 2**30 + 11
    print(
        "End residue, totient, CRT bit bounds",
        target,
        phi,
        primorial_bits,
        56 * TAG_COUNT,
    )

    remaining = TAG_COUNT
    for segment in prime_segments(T, (1 << 28) - 1):
        inert = segment[segment % 8 >= 5]
        if remaining <= len(inert):
            last = int(inert[remaining - 1])
            assert fmpz(last).is_prime() and last % 8 in (5, 7)
            print("Tag count and final prime", TAG_COUNT, last)
            break
        remaining -= len(inert)
    else:
        raise AssertionError("Insufficient inert primes")


def check_pair_probability():
    """Exhaust the ordered pairs for two small inert tags."""
    for r in (5, 7):
        square = r * r
        hits = [[0] * square for _ in range(square)]
        choices = 0
        for left in range(square):
            for right in range(square):
                if (left - right) % r == 0:
                    continue
                choices += 1
                hits[left][(r - right) % square] += 1
                hits[right][(r - left) % square] += 1
        assert choices == square * (square - r)
        for z in range(square):
            for high in range(square):
                expected = 2 if (z + high) % r else 0
                assert hits[z][high] == expected


def scale_mask(n):
    """Parity of representations at each scale, independently enumerated."""
    result = 0
    for y in range(1, isqrt(n // 8) + 1):
        rem = n - 8 * y * y
        if isqrt(rem) ** 2 == rem:
            result ^= y & -y
    return result


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            column = row.bit_length() - 1
            if column not in pivots:
                pivots[column] = row
                break
            row ^= pivots[column]
    return len(pivots)


def check_grid(primes, exponent, split, tags, direct=False):
    """Build the whole minor and both shifted XOR matrices."""
    step = 15 << exponent
    length = 5
    low = 1 << split
    suffixes = [n % low for n in primes]
    assert len(set(suffixes)) == len(primes)
    assert len({z % (15 * 49) for z in suffixes}) == 1
    matrices = [[0] * len(primes) for _ in range(2)]
    checked = 0
    for i, source in enumerate(primes):
        assert 1 << exponent <= source < 2 << exponent
        for j, suffix in enumerate(suffixes):
            start = source - suffixes[i] + suffix
            assert start % 240 == 17 and gcd(start, 30) == 1
            assert (start + length * step) % 49 == 7
            for bit, r in enumerate(tags):
                if (i ^ j) & (1 << bit):
                    assert start % (r * r) == r
            values = [start + step * t for t in range(length + 1)]
            flags = [int(fmpz(n).is_prime()) for n in values]
            assert flags[0] == (i == j) and flags[-1] == 0
            if direct:
                masks = [scale_mask(n) for n in values]
                assert masks[0].bit_count() == (i == j) and masks[-1] == 0
                marks = [x.bit_count() % 2 for x in masks]
                assert sum(marks[:-1]) % 2 ^ (sum(marks[1:]) % 2) == (i == j)
            for shift in range(2):
                matrices[shift][i] |= (sum(flags[shift : shift + length]) % 2) << j
            checked += len(flags)
    assert all(a ^ b == 1 << i for i, (a, b) in enumerate(zip(*matrices, strict=True)))
    ranks = [rank(rows) for rows in matrices]
    assert sum(ranks) >= len(primes)
    print(
        "Side, labels checked, direct scale flags, two XOR ranks",
        len(primes),
        checked,
        direct,
        *ranks,
    )


def crt(residues):
    result, modulus = 0, 1
    for value, prime_power in residues:
        lift = (value - result) * pow(modulus, -1, prime_power) % prime_power
        result += modulus * lift
        modulus *= prime_power
    return result, modulus


def constructed():
    """Choose small fixed ordered pairs (0, 1), then find actual diagonal primes."""
    exponent, split = 120, 52
    size = 1 << exponent
    low = 1 << split
    tags = (13, 23, 29, 31)
    assert 240 * 49 * prod(r**2 for r in tags) < low
    end = 5 * 15 * size
    diagonal = []
    for i in range(1 << len(tags)):
        suffix = [(17, 240), (7 - end, 49)]
        prefix = [(0, 15 * 49)]
        for bit, r in enumerate(tags):
            digit = (i >> bit) & 1
            suffix.append((digit, r**2))
            prefix.append(((r - (1 - digit)) * pow(low, -1, r**2), r**2))
        z, _ = crt(suffix)
        x, modulus = crt(prefix)
        first = size // low + (x - size // low) % modulus
        for high in range(first, 2 * size // low, modulus):
            n = high * low + z
            if fmpz(n).is_prime():
                diagonal.append(n)
                break
        else:
            raise AssertionError("No prime in this reduced signature")
    check_grid(diagonal, exponent, split, tags)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    constants()
    check_pair_probability()
    check_grid([476_588_417, 284_018_417], 28, 17, (13,), direct=True)
    constructed()
    print("CPU seconds", process_time() - started)
