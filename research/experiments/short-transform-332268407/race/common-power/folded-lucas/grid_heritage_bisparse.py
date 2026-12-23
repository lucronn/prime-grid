"""Bounds and exact reduced-grid checks for a second binary norm."""
from functools import cache
from itertools import product
from decimal import Decimal
from math import isqrt
from time import process_time


FIRST_H = 166_096_402


def high_bounds(bits, count):
    """Upper bounds on the distance of each successive word below h."""
    margin = bits + 7
    gap = 2 * bits + 4
    # Last three small-gap indicators and whether the last step was fast.
    states = {((True, True, True), False): (bits, 0)}
    bounds = [0, bits]
    for _ in range(2, count + 1):
        next_states = {}
        for (short, fast), (current, previous) in states.items():
            cap = 2 * current + margin
            slow_cap = current + previous + margin + gap
            moves = [
                (True, False, min(cap, current + gap)),
                (False, False, min(cap, slow_cap)),
            ]
            if not fast or short[0]:
                moves.append((False, True, cap))
            for small_gap, rapid, limit in moves:
                key = short[1:] + (small_gap,), rapid
                last, before = next_states.get(key, (0, 0))
                next_states[key] = max(limit, last), max(current, before)
        states = next_states
        bounds.append(max(last for last, _ in states.values()))
    return bounds


def height_bound(top, bits, size, valuation):
    """Meet every high prefix with the corresponding low prefix."""
    bound = top[size]
    gap = 2 * bits + 4
    low = max(gap, valuation)
    for i in range(2, size + 1):
        bound = min(bound, top[size + 1 - i] + low)
        low = 2 * low + gap
    return bound


def targets():
    assert {pow(-d, 63, 127) for d in (1, 2)} == {126}
    for bits in (1, 8, 16, 32, 64, 128, 1024, 100_000):
        top = high_bounds(bits, 60)
        gap = 2 * bits + 4
        unconditional = next(i for i, cap in enumerate(top) if cap >= FIRST_H)
        limits = [unconditional]
        for val in (1_000_000, 1024, gap):
            limits.append(next(i for i in range(1, len(top))
                               if height_bound(top, bits, i, val) >= FIRST_H))
        print("bits, first possible counts (any, <=1M, <=1024, <=2b+4)", bits, limits)
        if bits != 64:
            continue
        assert limits == [26, 32, 42, 44]
        assert top[25:27] == [133_922_929, 223_205_017]
        for size in (26, 32, 40, 43):
            low, high = gap, FIRST_H
            while low + 1 < high:
                mid = (low + high) // 2
                if height_bound(top, bits, size, mid) < FIRST_H:
                    low = mid
                else:
                    high = mid
            print("slots, necessary valuation", size, high)
            if size == 26:
                assert high == 45_847_367


def least_words(x, y, bits):
    """Minimize shared support using independent signed coefficients."""
    radix = 1 << bits

    def choices(n):
        whole, remainder = divmod(n, radix)
        return (whole, whole + 1) if remainder else (whole,)

    @cache
    def solve(a, b):
        if a < radix and b < radix:
            return int(bool(a or b))
        pair = a | b
        shift = (pair & -pair).bit_length() - 1
        if shift:
            return solve(a >> shift, b >> shift)
        return 1 + min(solve(c, d) for c, d in product(choices(a), choices(b)))

    answer = solve(abs(x), abs(y))
    solve.cache_clear()
    return answer


def brute_check():
    # Arbitrary positions, with overlap and cancellation. On [0,31]^2 an
    # optimal disjoint expansion ends at shift <=5, including a carry.
    for bits in (1, 2, 3):
        table = {}
        radius = (1 << bits) - 1
        for mask in range(64):
            values = {0}
            for i in range(6):
                if mask >> i & 1:
                    values = {v + (a << i) for v in values for a in range(-radius, radius + 1)}
            values = {v for v in values if 0 <= v < 32}
            for pair in product(values, repeat=2):
                table[pair] = min(table.get(pair, 7), mask.bit_count())
        assert len(table) == 32**2
        assert all(least_words(*pair, bits) == count for pair, count in table.items())
    print("Exhaustive small pairs", 3 * 32**2)


def coordinates(p, d, z):
    root = z * z % p
    if d == 2:
        root = root * (z + pow(z, -1, p)) % p
    assert (root * root + d) % p == 0
    old, x = p, min(root, p - root)
    while x * x > p:
        old, x = x, old % x
    y = isqrt((p - x * x) // d)
    if x % 2 == 0:
        assert d == 1
        x, y = y, x
    assert x * x + d * y * y == p and x % 2 and y and y % 2 == 0
    return x, y


def reduced():
    count = 0
    bounds = {bits: high_bounds(bits, 610) for bits in (1, 8, 64)}
    for j in range(8, 1201, 2):
        p = 1 + (127 << j)
        z = pow(3, (p - 1) // 8, p)
        if pow(z, 4, p) != p - 1:
            continue
        for d in (1, 2):
            x, y = coordinates(p, d, z)
            valuation = (y & -y).bit_length() - 1
            counts = [least_words(x, y, bits) for bits in (1, 8, 64)]
            for bits, size in zip((1, 8, 64), counts):
                assert j // 2 <= height_bound(bounds[bits], bits, size, valuation)
            if (j, d) == (24, 1):
                assert (x, y, counts[0]) == (32_767, 32_512, 3)
            print("j, d, v2(y), optimal slots for 1, 8, 64 bits", j, d, valuation, counts)
            count += 1
    assert count == 24
    print("Checked representations", count)


def varying_multiplier():
    successes = []
    for k in range(4, 301, 4):
        n = 1 + (1 << (4*k-1)) - (1 << (3*k))
        x = (1 << (2*k-1)) - 1
        y = (1 << (2*k-1)) - (1 << k)
        assert x*x + y*y == n and n % 12 == 5
        assert n == 1 + (((1 << (k-1)) - 1) << (3*k))
        if pow(3, (n-1)//2, n) == n-1:
            successes.append((k, n.bit_length()))
    assert successes == [(8, 31), (172, 687)]
    print("Variable multiplier Proth primes (k, bits)", successes)

    # Test all odd primes through the same bound as the 127-grid sieve.
    limit = 1 << 20
    flags = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((limit - p*p)//p + 1)
    primes = [p for p in range(3, limit + 1, 2) if flags[p]]
    assert len(primes) == 82_024
    remaining = []
    for k in range(83_048_204, 83_048_253, 4):
        divisor = next((q for q in primes
                        if (1 + pow(2, 4*k-1, q) - pow(2, 3*k, q)) % q == 0), None)
        if divisor:
            assert divisor % 4 == 1
            continue
        # The number lies between 2^(4k-2) and 2^(4k-1).
        lower = (4*k-2)*Decimal(2).log10()
        upper = (4*k-1)*Decimal(2).log10()
        assert int(lower) == int(upper) and int(lower) >= 99_999_999
        remaining.append((k, int(upper) + 1))
    print("Trial survivors (k, digits)", remaining)
    assert [k for k, digits in remaining] == [83_048_208, 83_048_228, 83_048_248]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    start = process_time()
    targets()
    brute_check()
    reduced()
    varying_multiplier()
    print("Single-thread CPU seconds", round(process_time() - start, 3))
