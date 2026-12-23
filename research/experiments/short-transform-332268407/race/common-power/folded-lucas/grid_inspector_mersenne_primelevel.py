"""Prime-exponent formulas and finite row skips for Mersenne count parity."""

import resource
from math import isqrt
from time import process_time

from grid_inspector_mersenne_total import packed, product, sparse, total_series, unpack


def theta(n, period, r):
    return sparse(n, lambda k: period * k * (k - 1) // 2 + r * k)


def prime_section(p, n, parity):
    cap = (1 << (n + 1)) - 1
    psi = [p * k * (k + 1) // 2 for k in range(isqrt(2 * n // p) + 1)]
    bits = packed(n, psi, theta(n, 2 * p, p + 1), theta(n, 4 * p, p + 1 - 2 * parity))
    divisor = theta(n, 2 * p, 1)
    while len(divisor) > 1:
        bits = product(bits, divisor, cap)
        divisor = [2 * j for j in divisor if 2 * j <= n]
    return bits


def quadrants(p, limit):
    # Both positive and reflected quadrants contribute off the Mersenne sequence.
    result = bytearray(limit + 1)
    for a in range(limit // (2 * p + 1) + 1):
        for i in range(a * (2 * p + 1), limit + 1, 4 * p * a + 1):
            result[i] ^= 1
    for a in range(1, (limit + 1) // (2 * p - 1) + 1):
        for i in range(a * (2 * p - 1) - 1, limit + 1, 4 * p * a - 1):
            result[i] ^= 1
    return result


def row_classes(p, primes):
    """Enumerate allowable center rows modulo a product by the Chinese remainder theorem."""
    period = 1
    offsets = [0]
    start = 1 << (p - 1)
    step = 8 * p * p
    for ell in primes:
        assert 2 < ell < p
        m = (2 * start - 1) % ell
        squares = {t * t % ell for t in range(ell)}
        allowed = [
            a for a in range(ell) if ((start - step * a) ** 2 - m) % ell in squares
        ]
        assert len(allowed) == (ell + (1 if m in squares else -1)) // 2
        inverse = pow(period, -1, ell)
        offsets = [
            r + period * ((a - r) * inverse % ell) for a in allowed for r in offsets
        ]
        period *= ell
    return period, offsets


def split_count(p, boundary, primes):
    """Read the first triangular layers, then the surviving center rows."""
    m = (1 << p) - 1
    index = (m - 1 - 2 * p) // (4 * p)
    count = 1
    seen = 0
    for h in range(1, boundary + 1):
        if h % 4 not in (0, (-p) % 4):
            continue
        row, remainder = divmod(index + p * h * (h - 1), 1 + 2 * p * h)
        if remainder == 0 and row >= h:
            count += 1
        seen += 1
    low = 1 + 2 * p * (boundary + 1)
    if low * low > m:
        return count, seen, 0, 0
    cap = (low + m // low) // 2
    start = 1 << (p - 1)
    step = 8 * p * p
    first = (start - cap + step - 1) // step
    last = (start - isqrt(m) - 1) // step
    period, offsets = row_classes(p, primes)
    tested = 0
    for r in offsets:
        for j in range(first + (r - first) % period, last + 1, period):
            center = start - step * j
            value = (center * center - m) // (p * p)
            count += isqrt(value) ** 2 == value
            tested += 1
    return count, seen, max(last + 1 - first, 0), tested


def coefficient_tests():
    limit = 2**16 - 1
    exponents = (3, 5, 7, 11, 13, 17, 19, 23, 29)
    checks = 0
    for p in exponents:
        both = quadrants(p, 2 * limit + 1)
        for parity in range(2):
            assert unpack(prime_section(p, limit, parity), limit) == both[parity::2]
            checks += limit + 1
    print("Two-quadrant coefficients", checks)
    for p in exponents:
        n = (1 << p) - 1
        i = (n - 1 - 2 * p) // (4 * p)
        t = process_time()
        bit = prime_section(p, i // 2, i % 2) >> (i // 2) & 1
        small = process_time() - t
        reference = sum(n % a == 0 for a in range(1, isqrt(n) + 1, 2))
        assert bit == reference % 2
        if p in (19, 23):
            old = (n - 7) // 24
            t = process_time()
            assert total_series(old) >> old & 1 == bit
            print(
                "p, indices, prime-level vs fixed ms",
                p,
                i // 2,
                old,
                round(1000 * small, 3),
                round(1000 * (process_time() - t), 3),
            )
        if p == 29:
            print("p, index, prime-level ms", p, i // 2, round(1000 * small, 3))
        if p in (19, 23, 29):
            t = process_time()
            for _ in range(1000):
                lucas_lehmer(p)
            print(
                "Lucas-Lehmer mean microseconds", round(1000 * (process_time() - t), 4)
            )


def laurent_count(p):
    """Read the two unary supports directly at the signed target."""
    m = (1 << p) - 1
    step = 8 * p * p
    top = (m + 1) // 2
    c = top % step
    target, rem = divmod(m + p * p - c * c, step)
    assert rem == 0
    count = 0
    for k in range((top - c) // step + 1):
        difference = step * k * k + 2 * c * k - target
        if difference >= 0:
            count += isqrt(8 * difference + 1) ** 2 == 8 * difference + 1
    return count


def lucas_lehmer(p):
    m = (1 << p) - 1
    a = 4
    for _ in range(p - 2):
        a = (a * a - 2) % m
    return a == 0


def row_tests():
    for m in range(256):
        left = sorted(a * (2 * (m - a) + 1) for a in range(m + 1))
        assert left == [h * (2 * m + 1 - h) // 2 for h in range(m + 1)]
    cases = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        m = (1 << p) - 1
        count = sum(m % a == 0 for a in range(1, isqrt(m) + 1, 2))
        assert lucas_lehmer(p) == (count == 1)
        if p <= 31:
            assert laurent_count(p) == count
        primes = tuple(q for q in (3, 5, 7, 11, 13, 17, 19) if q < p)
        for boundary in (0, 1, 3, 9, 63, 511):
            if m // (16 * p**3 * (boundary + 1)) > 250_000:
                continue
            for wheel in ((), primes[:3], primes):
                got, seen, rows, tested = split_count(p, boundary, wheel)
                assert got == count
                if boundary == 511 and wheel == primes and p >= 31:
                    print(
                        "p, count, boundary terms, rows, surviving rows",
                        p,
                        got,
                        seen,
                        rows,
                        tested,
                    )
                cases += 1
    print("Triangular row identities and full counts", 256, cases)


def scale():
    p = 332_192_831
    length = 6_260_000
    assert 10 * 2**27 > (length + 1) * 27 * 7
    assert 2**27 < p and p > 2**28
    assert 2**31 < 8 * p < 2**32 and 2**59 < 8 * p * p < 2**60
    assert p > 128 and (p - 32 + 1, p - 60 + 1) == (332_192_800, 332_192_772)
    discount = length - 22
    assert length + 3 < 1 << 23
    wheel = 27 * length
    boundary = (p - 88 - discount) // 2
    raw = p - 88 - boundary
    sent = raw - discount
    assert (wheel, boundary, raw, sent) == (
        169_020_000,
        162_966_382,
        169_226_361,
        162_966_383,
    )
    assert wheel - discount + 3 < boundary
    print(
        "Wheel bits, boundary, raw and final exponents",
        wheel,
        boundary,
        raw,
        sent,
        sent + 1,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    start = process_time()
    scale()
    coefficient_tests()
    row_tests()
    print("CPU seconds", process_time() - start)
