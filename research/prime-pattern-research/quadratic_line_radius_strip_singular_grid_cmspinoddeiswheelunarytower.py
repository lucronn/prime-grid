"""Check the unary rotations, the odd-factor descent and binary moment orbits."""

from collections import Counter
from functools import lru_cache
from math import isqrt


LIMIT = 16_383
MASK = (1 << (LIMIT + 1)) - 1
ROOT = isqrt(LIMIT)


def product(left, right):
    if left.bit_count() < right.bit_count():
        left, right = right, left
    out = 0
    while right:
        low = right & -right
        out ^= left << (low.bit_length() - 1)
        right -= low
    return out & MASK


@lru_cache(None)
def unary(modulus, c, scale=1):
    out = 0
    first = -ROOT + (c + ROOT) % modulus
    for n in range(first, ROOT + 1, modulus):
        if scale * n * n <= LIMIT:
            out ^= 1 << (scale * n * n)
    return out


def classes(modulus):
    return range(1, modulus // 2, 2)


def paired(e, modulus):
    return min(e % modulus, -e % modulus)


def direct(modulus):
    by_address = dict.fromkeys(classes(modulus), 0)
    for m in range(1, ROOT + 1, 2):
        for n in range(1, isqrt((LIMIT - m * m) // 2) + 1, 2):
            by_address[paired(m * n, modulus)] ^= 1 << (m * m + 2 * n * n)
    return by_address


def check_rotations(modulus, stats):
    half = modulus // 2
    quarter = modulus // 4
    extra = unary(4, 1, modulus * modulus // 8)
    for c in classes(modulus):
        left = unary(modulus, c)
        other = unary(modulus, c + half)
        assert left ^ other == unary(half, c)
        assert product(left, other) == product(extra, unary(half, c + quarter, 2))
        stats["sibling products"] += 1
        for d in classes(modulus):
            cross = product(left, unary(modulus, d + half))
            cross ^= product(other, unary(modulus, d))
            r = (c + d) // 2 + quarter
            s = (c - d) // 2 + quarter
            assert cross == product(unary(half, r, 2), unary(half, s, 2))
            stats["cross products"] += 1


def check_factor(modulus, table, lower, stats):
    half = modulus // 2
    quarter = modulus // 4
    extra = unary(4, 1, modulus * modulus // 8)
    basis = {}
    for e, series in table.items():
        value = series
        while value and value.bit_length() in basis:
            value ^= basis[value.bit_length()]
        assert value
        basis[value.bit_length()] = value
        coarse = lower[paired(e, half)]
        coarse ^= product(extra, lower[paired(e + quarter, half)])
        stats["omitting cross term, wrong bits"] += (coarse ^ series).bit_count()
        for c in classes(half):
            d = e * pow(c, -1, modulus) % modulus
            r = (c + d) // 2 + quarter
            s = (c - d) // 2 + quarter
            term = product(unary(half, r, 2), unary(half, s, 2))
            coarse ^= product(unary(half, d), term)
        assert series == coarse
        stats["direct address series"] += 1
        stats["address coefficients"] += LIMIT + 1
    return len(basis)


def check_moments(modulus, table, stats):
    dickson = [0, 2]
    for _ in range(2, modulus // 2):
        dickson.append((dickson[-1] << 1) ^ dickson[-2])
    degrees = []
    for j in range(1, modulus // 2, 2):
        selected = [e for e in table if dickson[e] & (1 << j)]
        orbit = set()
        for _ in range(modulus // 8):
            moment = 0
            for e in selected:
                moment ^= table[e]
            orbit.add(moment)
            selected = [paired(25 * e, modulus) for e in selected]
        degree = max(1, (1 << j.bit_length()) // 4)
        assert len(orbit) == degree
        degrees.append(degree)
        stats["moment orbits"] += 1
    return max(degrees)


def check():
    stats = Counter()
    lower = direct(4)
    for modulus in (8, 16, 32, 64, 128):
        table = direct(modulus)
        check_rotations(modulus, stats)
        rank = check_factor(modulus, table, lower, stats)
        degree = check_moments(modulus, table, stats)
        print(f"M={modulus}, binary rank={rank}, largest moment orbit={degree}")
        lower = table
    assert stats["omitting cross term, wrong bits"]
    print(dict(stats))


if __name__ == "__main__":
    check()
