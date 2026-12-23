"""Check fixed-base Jacobi probes on a scaled Proth row. See grid_parallel_character.md."""
from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_strip_holdout import small_primes

M = 332_192_810
FIRST = 1 + 6 * (1 << 26)


def check_bound(m, last, height):
    """Sufficient exponent bound for separated rational offsets."""
    assert m >= 4 and m % 2 == 0 and 0 <= last <= m - 3 and height >= 1
    required = last.bit_length() + 2 + (height << (last + 1))
    assert required < m - last
    print("m, last, height, required, limit", m, last, height, required, m - last)


def production():
    check_bound(M, 27, 1)
    check_bound(M, 25, 4)
    check_bound(M, 11, 59_000)
    raw = 26 * 2 * 16
    independent = raw - 25 * isqrt(16)
    assert (raw, independent) == (832, 732)
    delta = 6 * (1 + 6 * 1023)
    assert 255 * 3**delta < 1 << 59_000
    print("integer probes, independent, maximum adjacent h shift", raw, independent, delta)


def check_row():
    m = 30
    check_bound(m, 1, 1)
    limit = 100_000
    offsets = (-2, -1, 1, 2)
    primes = Counter()
    composites = Counter()
    screened = Counter()
    skipped = Counter()
    live = bytearray([1]) * limit
    for divisor in small_primes(16_411):
        if divisor < 5:
            continue
        first = (-pow(2, -m, divisor) - FIRST) * pow(6, -1, divisor) % divisor
        live[first::divisor] = bytes(1 + (limit - 1 - first) // divisor)
    for y in range(limit):
        h = FIRST + 6 * y
        n = 1 + (h << m)
        assert h < 1 << m and n % 24 == 17
        if n % 5 == 0:
            skipped["multiple_of_5"] += 1
            continue
        x = pow(3, h, n)
        x_squared = x * x % n
        values = [z - r for z in (x, x_squared) for r in offsets]
        signs = tuple(int(fmpz(v).jacobi(n)) for v in values)
        # X_1 - 1 = (X_0 - 1)(X_0 + 1), even for nonunits.
        assert signs[6] == signs[2] * signs[1]
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(x_squared, 1 << (m - 2), n) == n - 1)
        if prime:
            assert live[y]
            for v, sign in zip(values, signs):
                assert pow(v, (n - 1) // 2, n) == sign % n
        if 0 in signs:
            if live[y]:
                assert any(1 < gcd(v, n) < n for v in values)
            skipped["prime_zero" if prime else "composite_zero"] += 1
            continue
        key = (y % 5, signs[:6] + signs[7:])
        counts = primes if prime else composites
        counts[key] += 1
        if live[y] and not prime:
            screened[key] += 1
    assert sum(skipped.values()) + primes.total() + composites.total() == limit
    assert len(primes) == 4 * 2**7
    assert screened.keys() == composites.keys() == primes.keys()
    print("positions, multiples of 5, prime zeros, composite zeros", limit,
          skipped["multiple_of_5"], skipped["prime_zero"], skipped["composite_zero"])
    print("survivors through 16411, zeros", sum(live),
          sum(live) - primes.total() - screened.total())
    for kind, counts in (("prime", primes), ("composite", composites),
                         ("screened composite", screened)):
        print(kind, "unit labels, classes, min, max", counts.total(), len(counts),
              min(counts.values()), max(counts.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    production()
    check_row()
    print("CPU seconds", round(process_time() - start, 3))
