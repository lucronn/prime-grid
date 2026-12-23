"""Finite exact controls for the binary theta identities in gfn_theta_doubling.md."""

from collections import Counter
from math import isqrt


def valuation(n):
    assert n
    return (n & -n).bit_length() - 1


def odd_divisors(n):
    """Enumerate actual denominators of a small positive Lambert exponent."""
    n >>= valuation(n)
    divisors = [1]
    p = 3
    while p * p <= n:
        if n % p == 0:
            current = divisors.copy()
            while n % p == 0:
                n //= p
                current = [p * d for d in current]
                divisors.extend(current)
        p += 2
    if n > 1:
        divisors += [n * d for d in divisors]
    return divisors


def theta_parities(a, index):
    """Return the two k-parities separately for [z^index] Theta_a T."""
    bits = [0, 0]
    bound = isqrt(index // a) + 1
    for k in range(-bound, bound + 1):
        residue = index - a * k * k - k
        if residue > 0 and isqrt(residue) ** 2 == residue:
            bits[k % 2] ^= 1
    return bits


def circle_bit(n, depth):
    """Direct [z^n] T^(1+2^(depth+2)), including fractional normalized indices."""
    modulus = 1 << (depth + 2)
    circles = 0
    for c in range(1, isqrt((n - 1) // modulus) + 1):
        rest = n - modulus * c * c
        circles += int(isqrt(rest) ** 2 == rest)
    return circles % 2


def check_orbit(a, y, k, denominator, exponent, counts):
    """Reconstruct and check a signed solution and its two involutions."""
    d = denominator if denominator % a == 1 else -denominator
    m = (d - 1) // a
    e = exponent // d
    t, rem = divmod(k + e, a)
    assert rem == 0
    u, v = k - a * t, k + a * t - m
    assert -d * u == exponent and u * v == y * y - a * a * t * t - t
    assert u + a * t == k and u - v + 2 * a * t == m and u == -e
    assert (d * v > 0) == (u * v < 0)
    assert -v - (-u) + 2 * a * t == m
    swapped_m = v - u + 2 * a * t
    assert swapped_m == 4 * a * t - m
    assert (swapped_m % (4 * a) == 0) == (m % (4 * a) == 0)
    if m % (4 * a):
        assert valuation(swapped_m) == valuation(m)
    counts["positive d" if d > 0 else "negative d"] += 1
    if u == -v:
        assert m == 2 * k and d > 0 and (4 * a * a * y * y + 1) % d == 0
        counts["reflection fixed"] += 1
    elif u == v:
        assert m == 2 * a * t
        counts["swap fixed"] += 1
    else:
        counts["uv positive" if u * v > 0 else "uv negative"] += 1


def check_row(x, r, counts, examples):
    a = 1 << r
    y = x // (2 * a)
    index = a * y * y
    n = x * x + 1
    levels = Counter()
    unit = 0
    for k in range(-y, y):
        exponent = index - a * k * k - k
        assert exponent > 0
        for d in odd_divisors(exponent):
            if d == 1:
                unit ^= 1
            else:
                level = max(valuation(d - 1), valuation(d + 1))
                levels[level] ^= 1
            if d % a in (1, a - 1):
                check_orbit(a, y, k, d, exponent, counts)

    # Independent trial division at N, including d = 1 in every tail.
    divisors = [d for d in range(1, x + 1) if n % d == 0]
    exact = Counter(valuation(d - 1) for d in divisors if d > 1)
    upper = sum(d % (2 * a) == 1 for d in divisors) % 2
    block = (unit + sum(bit for s, bit in levels.items() if s >= r)) % 2
    even, odd = theta_parities(a * a, y * y)
    assert block == upper ^ even ^ odd
    assert levels[r] == 0
    for s in range(r + 1, 2 * r + 1):
        assert levels[s] == exact[s] % 2
        counts["interior levels"] += 1
    assert levels[2 * r + 1] == (exact[2 * r + 1] % 2) ^ odd
    tail = (unit + sum(bit for s, bit in levels.items() if s >= 2 * r + 2)) % 2
    tail_div = sum(d % (4 * a * a) == 1 for d in divisors) % 2
    assert tail == tail_div ^ even
    if y % 2 == 0:
        assert even == sum(theta_parities(4 * a * a, y * y // 4)) % 2
        counts["even descent"] += 1
    low = sum(levels[s] for s in range(2, r)) % 2
    here = sum(theta_parities(a, index)) % 2
    next_bit = sum(theta_parities(2 * a, index // 2)) % 2
    assert here ^ next_bit == block ^ low
    if r % 2 == 0:
        assert here == circle_bit(n, r)
        counts["circle checks"] += 1
    for name, bit in (("exception needed", odd), ("small levels needed", low)):
        if bit:
            counts[name] += 1
            examples.setdefault(name, (x, r))
    counts["rows"] += 1


def check_deep(x, r, counts, examples):
    """Check each level after M ceases to be a multiple of A."""
    n = x * x + 1
    a = 1 << r
    index = (n - 1) // (4 * a)
    cut = 2 * valuation(x) - 1
    bound = isqrt(index // a) + 1
    bits = Counter()
    unit = 0
    for k in range(-bound, bound + 1):
        residue = index - a * k * k - k
        if residue <= 0:
            continue
        for d in odd_divisors(residue):
            if d == 1:
                unit ^= 1
            else:
                bits[valuation(d * d - 1) - 1] ^= 1
    exact = Counter(valuation(d - 1) for d in range(2, x + 1) if n % d == 0)
    doubled = circle_bit(n, 2 * r)
    assert bits[r] == 0
    for s in range(r + 1, cut):
        assert bits[s] == exact[s] % 2
        counts["deep interior levels"] += 1
    assert bits[cut] == (exact[cut] % 2) ^ doubled
    tail = (unit + sum(bit for s, bit in bits.items() if s > cut)) % 2
    assert tail == (1 + sum(num for s, num in exact.items() if s > cut)) % 2
    upper = (unit + sum(bit for s, bit in bits.items() if s >= r)) % 2
    assert upper == ((1 + sum(num for s, num in exact.items() if s > r)) % 2) ^ doubled
    assert (unit + sum(bits.values())) % 2 == circle_bit(n, r) ^ circle_bit(n, r + 1)
    if doubled:
        counts["deep correction"] += 1
        examples.setdefault("deep correction", (x, r))
    counts["deep rows"] += 1


def multiply_theta(a, polynomial, limit):
    result = 0
    for k in range(-limit, limit + 1):
        degree = a * k * k + k
        if degree <= limit:
            result ^= polynomial << degree
    return result & ((1 << (limit + 1)) - 1)


def check_series(counts, limit=512):
    """Use binary polynomial operations and direct multiples, without row code."""
    squares = sum(1 << (j * j) for j in range(1, isqrt(limit) + 1))
    odd_mask = sum(1 << j for j in range(1, limit + 1, 2))
    for a in (4, 8, 16, 32, 64):
        lambert = diagonal = 0
        for d in range(1, limit + 1, 2):
            series = sum(1 << j for j in range(d, limit + 1, d))
            if d % a in (1, a - 1):
                lambert ^= series
            if d % (2 * a) in (a - 1, a + 1):
                diagonal ^= series
        theta = multiply_theta(a, 1, limit)
        assert multiply_theta(a, diagonal, limit) == theta & odd_mask
        if a == 4:
            twice = sum(1 << (2 * j * j) for j in range(1, isqrt(limit // 2) + 1))
            assert lambert == squares ^ twice
        lhs = multiply_theta(a, lambert, limit)
        doubled = multiply_theta(a * a, squares, limit)
        for index in range(1, limit + 1):
            n = 4 * a * index + 1
            root = isqrt(n)
            signed = [d for d in range(-root, root + 1)
                      if d % (2 * a) == 1 and d * d < n and n % d == 0]
            correction = 0
            if root * root == n:
                p = root if root % (2 * a) == 1 else -root
                assert p % (2 * a) == 1
                correction = int(p < 0)
                counts["all negative roots" if p < 0 else "all positive roots"] += 1
            bit = circle_bit(n, 2 * valuation(a))
            assert (lhs >> index) & 1 == (len(signed) % 2) ^ bit ^ correction
            counts["all indices"] += 1
            if index % a:
                continue
            counts["negative trial divisors"] += sum(d < 0 for d in signed)
            if root * root == n:
                assert p % (2 * a * a) == 1
                counts["negative root" if p < 0 else "positive root"] += 1
            assert bit == (doubled >> (index // a)) & 1
            counts["general indices"] += 1


def main():
    targets = {(1 << h) * w for h in range(3, 10) for w in range(1, 16, 2)}
    targets.update(b ** 2 for b in range(4, 65, 4))
    targets.update(b ** 4 for b in (4, 8))
    counts = Counter()
    examples = {}
    for x in sorted(targets):
        for r in range(2, valuation(x)):
            check_row(x, r, counts, examples)
        for r in range(valuation(x), 2 * valuation(x) - 1):
            check_deep(x, r, counts, examples)
    check_series(counts)
    for key in ("positive d", "negative d", "reflection fixed", "swap fixed",
                "uv positive", "uv negative", "negative trial divisors",
                "positive root", "negative root", "exception needed",
                "small levels needed", "deep correction"):
        assert counts[key] > 0, key
    print("unique X", len(targets))
    print(dict(sorted(counts.items())))
    print("first (X, r)", examples)


if __name__ == "__main__":
    main()
