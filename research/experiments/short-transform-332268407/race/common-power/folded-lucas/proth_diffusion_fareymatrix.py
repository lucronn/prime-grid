"""Certify empty high 2-adic layers of x^2 + 58 y^2 = 1 + 58 S^2."""

from collections import Counter
from functools import cache
from math import isqrt, prod
from time import process_time

U = 166_096_403
SIZE = 1 << 26
FIRST = 3073
LAST = FIRST + 6 * (SIZE - 1)
TOP = (U + 29) // 2
LAYERS = 8


def progression(t, g, sign):
    """First positive L with integral v and odd-square residue modulo eight."""
    w = 58 // g
    scale = w * pow(4, t, g)
    matches = [
        ell for ell in range(1, 8 * g, 2)
        if (sign * ell - g) % 8 == 0 and (scale * ell - sign) % g == 0
    ]
    assert len(matches) == 1
    return matches[0]


def rows(t):
    shift = 2 * t - U + 1
    assert shift >= 0
    for g in (1, 29):
        w = 58 // g
        limit = isqrt(58 * LAST**2) // (w << shift)
        for sign in (1, -1):
            for ell in range(progression(t, g, sign), limit + 1, 8 * g):
                yield g, sign, ell


def check_rows(t, actual):
    # Start with the weaker determinant bound c q < 2 S, then test v modulo 8.
    expected = set()
    for g in (1, 29):
        w = 58 // g
        scale = w * pow(4, t, 8 * g)
        for ell in range(1, 1 << (U + 30 - 2 * t), 2):
            if (2 * w * ell)**2 << (4 * t - 2 * U) >= 58 * LAST**2:
                break
            for sign in (1, -1):
                value, rem = divmod(scale * ell - sign, g)
                if rem == 0 and (-ell * value) % 8 == 1:
                    expected.add((g, sign, ell))
    assert len(expected) == len(actual) and expected == set(actual)


def small_check():
    cases = points = 0
    for u in range(7, 13):
        for t in range(2, u - 2):
            step = 1 << (t + 1)
            for s in range(1, 193, 6):
                radius = s << u
                n = 1 + 58 * radius**2
                direct = set()
                for y in range(step, radius, 2 * step):
                    x = isqrt(n - 58 * y**2)
                    if x**2 + 58 * y**2 == n:
                        direct.add((x, y))
                recovered = []
                for g in (1, 29):
                    factor = (58 // g) * 4**t
                    for sign in (1, -1):
                        start = progression(t, g, sign)
                        limit = (isqrt(n - 1) + sign) // (2 * factor)
                        for ell in range(start, limit + 1, 8 * g):
                            v = (factor * ell - sign) // g
                            square = (radius // step)**2 - ell * v
                            j = isqrt(square)
                            if j**2 == square and j:
                                recovered.append((2 * factor * ell - sign, step * j))
                assert len(direct) == len(recovered) and direct == set(recovered)
                cases += 1
                points += len(direct)
    assert points > 0
    print("small label-layer checks, points", cases, points)


PRIMES = tuple(
    p for p in range(3, 251, 2)
    if all(p % q for q in range(3, isqrt(p) + 1, 2))
)
WHEEL = (5, 7, 11, 13)
STEP = prod(WHEEL)
WIDTH = (SIZE + STEP - 1) // STEP
MASK = (1 << WIDTH) - 1


@cache
def coefficients(t, g, p):
    # The extra factor g retains the quotient modulo p even at p = g = 29.
    return (58 // g) * pow(4, t, p * g) % (p * g), pow(4, t + 1 - U, p)


def offset(t, g, sign, ell, p):
    factor, shift = coefficients(t, g, p)
    return ell * ((factor * ell - sign) // g) * shift % p


def check_offsets(t, g, sign, ell):
    for p in PRIMES:
        x = (2 * (58 // g) * pow(4, t, 58 * p) * ell - sign) % (58 * p)
        quotient, rem = divmod(x**2 - 1, 58)
        assert rem == 0
        assert quotient * pow(4, -U, p) % p == offset(t, g, sign, ell, p)


@cache
def good(p, d):
    squares = {a**2 % p for a in range(p)}
    accepted = [((FIRST + 6 * x)**2 - d) % p in squares for x in range(p)]
    for x, passes in enumerate(accepted):
        value = (FIRST + 6 * x)**2 - d
        assert passes == (pow(value, (p - 1) // 2, p) in (0, 1))
    return accepted


@cache
def bits(p, d):
    accepted = good(p, d)
    period = sum(1 << j for j in range(p) if accepted[j * STEP % p])
    copies = (WIDTH + 2 * p - 1) // p
    repeated = period * (((1 << (p * copies)) - 1) // ((1 << p) - 1))
    inv = pow(STEP, -1, p)
    by_origin = [(repeated >> (x * inv % p)) & MASK for x in range(p)]
    for x, word in enumerate(by_origin):
        assert word >> p == word & (MASK >> p)
        head = word & ((1 << p) - 1)
        for j in range(p):
            assert bool((head >> j) & 1) == accepted[(x + j * STEP) % p]
    return by_origin


def wheel(row):
    origins = [0]
    modulus = 1
    for p in WHEEL:
        accepted = good(p, offset(*row, p))
        origins = [
            x + b for x in origins for b in range(0, modulus * p, modulus)
            if accepted[(x + b) % p]
        ]
        modulus *= p
    return origins


def certify(row):
    _, g, sign, ell = row
    if not good(3, offset(*row, 3))[0]:
        return 3
    if g == 1 and sign == 1 and isqrt(ell)**2 == ell:
        return 2

    tables = [(p, bits(p, offset(*row, p))) for p in PRIMES if 13 < p <= 73]
    final = 13
    for x in wheel(row):
        # The last wheel block extends only through (SIZE-1) mod STEP.
        active = MASK if x <= (SIZE - 1) % STEP else MASK >> 1
        for p, table in tables:
            active &= table[x % p]
            if not active:
                final = max(final, p)
                break
        while active:
            bit = active & -active
            i = x + STEP * (bit.bit_length() - 1)
            assert i < SIZE
            for p in PRIMES:
                if p > 73 and not good(p, offset(*row, p))[i % p]:
                    final = max(final, p)
                    break
            else:
                raise AssertionError(("survivor", row, i))
            active ^= bit
    return final


def obstruction(stop):
    modulus = prod(p for p in PRIMES if p <= stop)
    ell = (-modulus % 8) * modulus
    last_t = (U + 7 - ell.bit_length()) // 2
    assert ell % 8 == 7
    assert 4 * 59 * 2**14 < FIRST**2
    assert ell < 1 << (U - 2 * last_t + 7)
    for p in PRIMES:
        if p <= stop:
            assert offset(last_t, 1, -1, ell, p) == 0
    print("fixed filter cap, L bits, guaranteed layers 1 through", stop, ell.bit_length(), last_t)


def main():
    start = process_time()
    small_check()
    print("control CPU seconds", round(process_time() - start, 4))
    begin = process_time()
    totals = Counter()
    print("layer rows ruled_at_2 ruled_at_3 max_prime")
    for t in range(TOP, TOP - LAYERS, -1):
        candidates = list(rows(t))
        check_rows(t, candidates)
        counts = Counter()
        for g, sign, ell in candidates:
            row = t, g, sign, ell
            check_offsets(*row)
            counts[certify(row)] += 1
        print(t, len(candidates), counts[2], counts[3], max(counts, default=0))
        totals.update(counts)
    print("all rows", totals.total(), totals[2], totals[3], max(totals))
    obstruction(max(totals))
    print("target CPU seconds", round(process_time() - begin, 4))


if __name__ == "__main__":
    main()
