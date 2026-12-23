"""Check one-index dyadic filters for the odd-square theta product."""

from collections import Counter
from functools import cache
from itertools import product
from math import comb, isqrt


@cache
def signed_roots(bits):
    """One root of each sign modulo the half-period, found by enumeration."""
    half = 1 << (bits - 1)
    roots = {}
    for b in range(1, half, 4):
        residue = b * b % (2 * half)
        assert residue not in roots
        roots[residue] = (b, half - b)
    return roots


def square(value):
    return isqrt(value) ** 2 == value


def panel(levels, inputs):
    counts = Counter()
    for j, y in product(levels, inputs):
        a = 1 << (2 * j - 2)
        x = y << j
        n = x * x + 1
        bits = y.bit_length() + 1
        eligible = (y * y - a - 1) % 8
        lo = -((x + 1) // (2 * a))
        hi = (x - 1) // (2 * a)
        first = lo + (1 - lo) % 2
        odd_count = len(range(first, hi + 1, 2))
        counts["rows"] += 1
        counts["odd_k"] += odd_count
        hits = 0
        fixed_hits = 0
        for k in range(first, hi + 1, 2):
            residual = y * y - a * k * k - k
            assert 0 < residual < y * y
            if k % 8 != eligible:
                assert residual % 8 != 1
                continue
            counts["eligible"] += 1
            for t in (bits, bits + 1):
                roots = signed_roots(t)[residual % (1 << t)]
                match = min(roots) < y
                if t == bits:
                    assert match
                elif match:
                    counts["next_pass"] += 1
                else:
                    counts["next_reject"] += 1
            if square(residual):
                assert match
                hits += 1
                fixed_hits += k % 8 == 7
        direct = sum(square(n - (b << j) ** 2) for b in range(1, y, 2))
        assert direct == hits
        counts["hits"] += hits
        counts["nonzero_bits"] += hits % 2
        counts["fixed_class_bit_errors"] += (fixed_hits ^ direct) & 1
    assert counts["next_reject"] and counts["fixed_class_bit_errors"]
    return counts


def progressions():
    counts = Counter()
    for bits in range(4, 15):
        roots = signed_roots(bits)
        modulus = 1 << bits
        for j, y in product((2, 3, 5, 8), (4, 6, 18, 64, 258)):
            a = 1 << (2 * j - 2)
            first = (y * y - a - 1) % 8 - 16
            starts = range(first, first + 32, 8)
            for k, ell, odd in product(starts, range(3, bits + 1), (1, 3, 5)):
                stride = odd << ell
                values = [(y * y - a * i * i - i) % modulus
                          for i in (k, k + stride, k + 2 * stride)]
                choices = product(*(roots[value] for value in values))
                lines = [(b, c - b) for b, c, d in choices
                         if (d - 2 * c + b) % (modulus // 2) == 0]
                line = lines[0] if lines else None
                assert (line is not None) == (2 * ell >= bits + 1)
                counts["triples"] += 1
                counts["relaxed_errors"] += (line is not None) != (2 * ell >= bits)
                if line is None:
                    continue
                counts["affine"] += 1
                b, step = line
                for i in range(9):
                    point = k + i * stride
                    residual = y * y - a * point * point - point
                    assert ((b + i * step) ** 2 - residual) % modulus == 0
    assert counts["relaxed_errors"]
    return counts


def positive_branch(value):
    """Lift the 1 modulo 4 branch using one new square bit per step."""
    root = 1
    for bit in range(3, 128):
        if (root * root - value) & (1 << bit):
            root += 1 << (bit - 1)
    assert (root * root - value) % (1 << 128) == 0
    return root


def higher_differences():
    counts = Counter()
    for j, y in product((2, 3, 5, 8), (4, 6, 18, 64, 258)):
        a = 1 << (2 * j - 2)
        start = (y * y - a - 1) % 8
        for k, ell, odd in product((start - 8, start), range(3, 9), (1, 3)):
            stride = odd << ell
            row = [positive_branch(y * y - a * i * i - i)
                   for i in range(k, k + 17 * stride, stride)]
            for n in range(1, 17):
                row = [v - u for u, v in zip(row, row[1:])]
                valuation = (row[0] & -row[0]).bit_length() - 1
                assert valuation == n * (ell - 1)
                counts["differences"] += 1
                counts["unshifted_errors"] += valuation != n * ell
    for n in range(1, 11):
        period = 1 << (n - 1).bit_length()
        masks = [sum((comb(i, d) % 2) << d for d in range(n))
                 for i in range(2 * period)]
        broken = 0
        for polynomial in range(1 << n):
            signs = [(mask & polynomial).bit_count() % 2 for mask in masks]
            assert signs[:period] == signs[period:]
            counts["sign_vectors"] += 1
            if signs[:period // 2] != signs[period // 2:period]:
                broken += 1
        if n > 1:
            assert broken
            counts["half_period_errors"] += broken
    return counts


if __name__ == "__main__":
    print("small", dict(panel(range(2, 5), range(4, 385, 2))))
    print("transfer", dict(panel(range(5, 9), range(386, 701, 2))))
    print("progressions", dict(progressions()))
    print("higher", dict(higher_differences()))
