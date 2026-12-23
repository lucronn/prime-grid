"""Square-class theta products with one known conjugate pair at every label."""

from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_heritage_classmass import reduce_form
from grid_parallel_pelldiskmiddense import SIZE, Q
from grid_parallel_pelldiskmiddensecheck import literal
from grid_parallel_pelldiskmiddensesimple import FLAG, Weight
from grid_strip_holdout import small_primes

LAST = 1 + 30 * (SIZE - 1)


def distinct_parts(limit, residue):
    """Count squarefree multipliers in one progression by square exclusion."""
    top = isqrt(limit)
    mu = [1] * (top + 1)
    for p in small_primes(top):
        for a in range(p, top + 1, p):
            mu[a] *= -1
        for a in range(p * p, top + 1, p * p):
            mu[a] = 0
    count = 0
    for a in range(1, top + 1):
        if gcd(a, 30) == 1:
            first = residue * pow(a * a, -1, 30) % 30
            count += mu[a] * ((limit // (a * a) + 30 - first) // 30)
    return count


def target():
    root_bound = isqrt(4 * LAST // 3)
    assert root_bound == 73_271 < 5**7
    assert root_bound * 5**7 < 2**33 and root_bound.bit_length() == 17
    assert LAST + 1 < 2**32 and Q % 4 == 0 and pow(2, Q, 5) == 1
    h = Q // 4 + 35
    assert 2 * h <= Q and 2 * h - 18 >= Q // 2 + 52
    assert {i * i % 30 for i in range(30) if gcd(i, 30) == 1} == {1, 19}
    first = distinct_parts(LAST, 1)
    second = distinct_parts(LAST // 49, 19)
    assert (first, second) == (127_491_493, 2_601_831)
    print("Root bound, high cutoff, distinct fields", root_bound, h, first + second)
    assert SIZE == 8 * FLAG and FLAG == 1 << 24
    assert FLAG % 2 == (FLAG // 2) % 2 == 0
    print("Known pairs, physical readout", SIZE, (0,) * 8)


def small_part(k):
    s = max(i for i in range(1, isqrt(k) + 1) if k % (i * i) == 0)
    return k // (s * s), s


def reduced(a, b, c):
    a, b, c = reduce_form(a, b, c)
    return a, abs(b) if a == c else b, c


def square_form(disc, r, b):
    """Lift a primitive unramified root modulo 2r to the square ideal."""
    value, rem = divmod(b * b - disc, 4 * r)
    assert rem == 0 and gcd(b, r) == 1
    root = b + 2 * r * (-value * pow(b, -1, r) % r)
    c, rem = divmod(root * root - disc, 4 * r * r)
    assert rem == 0
    return r * r, root, c


def twist(disc, r, b, exponent):
    """Multiply by one split ideal above 5 and remove opposite pairs."""
    reduced_r = r
    while reduced_r % 5 == 0:
        reduced_r //= 5
        exponent += 1 if b % 5 in (1, 2) else -1
    assert exponent > 0
    # Select the split root whose residue modulo five is one or two.
    root = next(i for i in (1, 2) if (i * i - disc) % 5 == 0)
    power = 5
    for _ in range(1, exponent):
        power *= 5
        root = (root - (root**2 - disc) * pow(2 * root, -1, power)) % power
    step = 2 * reduced_r
    adjusted = b + step * ((root - b) * pow(step, -1, power) % power)
    return square_form(disc, reduced_r * power, adjusted)


def classes(d):
    """Enumerate the ordinary and translated square classes independently."""
    disc = -d if d % 4 == 3 else -4 * d
    limit = isqrt(-disc // 3)
    exponent = 1
    while 5**exponent <= limit:
        exponent += 1
    ordinary = set()
    shifted = {}
    for r in range(1, limit + 1):
        if gcd(r, disc) != 1:
            continue
        for b in range(disc % 2, 2 * r, 2):
            if (b * b - disc) % (4 * r):
                continue
            ordinary.add(reduced(*square_form(disc, r, b)))
            form = twist(disc, r, b, exponent)
            key = reduced(*form)
            if key[0] == 1:
                shifted[key] = key
            elif key not in shifted or form < shifted[key]:
                shifted[key] = form
    assert ordinary == set(shifted) and any(a == 1 for a, _, _ in ordinary)
    assert all(a == 1 or a % 25 == 0 for a, _, _ in shifted.values())
    return shifted


def count_points(d, form, n, gap=1):
    """One orientation per pair of units, including the Gaussian exception."""
    a, b, c = form
    absolute = 4 * a * c - b * b
    total = 4 * a * n
    # A reduced class can put an actual solution on y = 0 even though
    # its unreduced square-leading representative cannot do so.
    count = int(n % a == 0 and isqrt(n // a) ** 2 == n // a)
    if d == 1:
        gap = max(gap, 2)
    for y in range(gap, isqrt(total // absolute) + 1, gap):
        square = total - absolute * y * y
        z = isqrt(square)
        if z * z == square:
            count += (z - b * y) % (2 * a) == 0
            count += z > 0 and (-z - b * y) % (2 * a) == 0
    return count


def tag(weight, j):
    x, v = divmod(j, 8)
    u = x ^ int(weight.offsets[v])
    return (FLAG | u) << (25 * weight.bucket(u, v))


def controls():
    width = 128
    weight = Weight.draw(np.random.default_rng(20261220))
    multipliers = [1 + 30 * j for j in range(width)]
    parts = [small_part(k)[0] for k in multipliers]
    forms = {d: classes(d) for d in sorted(set(parts))}
    assert len(forms) == distinct_parts(multipliers[-1], 1) + distinct_parts(
        multipliers[-1] // 49, 19
    )
    high_total = high_forms = 0
    for k, d in zip(multipliers, parts, strict=True):
        n = 1 + (k << 80)
        for a, b, c in forms[d].values():
            hits = count_points(d, (a, b, c), n, 1 << 40)
            assert hits == 2 * (a == 1)
            high_total += hits
            high_forms += 1
    print("Reduced high forms and oriented hits", high_forms, high_total)
    for q in (4, 8, 12, 16):
        primes = marks = corrections = total = 0
        direct = known = low = 0
        for j, d in enumerate(parts):
            n = 1 + (multipliers[j] << q)
            hits = sum(count_points(d, form, n) for form in forms[d])
            assert hits >= 2 and hits % 2 == 0
            if fmpz(n).is_prime():
                assert hits == 2
                primes += 1
            bit = literal(n)
            remaining = (hits // 2 - 1) % 2
            assert bit == (1 ^ remaining)
            word = tag(weight, j)
            direct ^= bit * word
            known ^= word
            low ^= remaining * word
            marks += bit
            corrections += remaining
            total += hits // 2
        assert direct == known ^ low
        print(
            "q, primes, marks, odd corrections, pairs",
            q,
            primes,
            marks,
            corrections,
            total,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    target()
    controls()
    print("CPU seconds", process_time() - start)
