"""Signed walks, rectangular differences, and finite dyadic logarithms."""

from collections import Counter
from math import inf

from quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble import branch, label
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor


BITS = 11
MODULUS = 1 << (BITS+2)


def valuation(n):
    return (n & -n).bit_length()-1 if n else inf


def sign(word, i):
    return -1 if word & (1 << i) else 1


def advance(state, word, start, stop):
    for j in range(start, stop):
        state = branch(*state, sign(word, j))
    return state


def cross_determinant(seed, word, n, left, right):
    p, q, r = advance(seed, word, 0, left)
    a, b, c = -1, -3, 2
    for j in range(n-1, right, -1):
        s = sign(word, j)
        a, b, c = s*b+c, -b+3*s*c, 2*a
    # Apply G^{-1} to the half column cross product before propagation.
    middle = advance((p*p+3*q*q, 2*r*q, -2*r*p), word, left+1, right)
    i, j, k = middle
    return (6*a*c*i - 6*a*b*j - (b*b+3*c*c)*k) << (right-left+1)


def rectangular_checks(seed, n, values, logarithms, stats):
    for left in range(n):
        for right in range(left+1, n):
            gap = right-left-1
            first, last = 1 << left, 1 << right
            for word in range(1 << n):
                if word & (first | last):
                    continue
                indices = word, word+first, word+last, word+first+last
                a, b, c, d = (values[k] for k in indices)
                det = a*d - b*c
                assert det == cross_determinant(seed, word, n, left, right)
                i, j, k, l = (logarithms[u] for u in indices)
                order = valuation((i-j-k+l) % (1 << BITS))
                if gap:
                    assert valuation(det) == gap+2 and order == gap
                    stats["separated"] += 1
                elif left:
                    assert valuation(det) == 4 and order == 2
                    stats["adjacent interior"] += 1
                else:
                    assert valuation(det) >= 5 and order >= 3
                    stats["adjacent initial"] += 1
                if left == 0 and right == n-1:
                    delta = a-b-c+d
                    p, q, _ = advance((0, 0, 1), word, 1, n-1)
                    assert delta == -36*(-p+2*q)
                    if gap >= 4:
                        minus = sign(word, n-3) < 0
                        assert valuation(delta) >= 5 and (valuation(delta) == 5) == minus
                        stats["scalar exact" if minus else "scalar extra"] += 1


def reconstruct(logarithms, word, radius):
    result = logarithms[0]
    while word:
        bit = 1 << (word.bit_length()-1)
        word ^= bit
        near = word & -(max(1, bit >> radius))
        result += logarithms[near+bit] - logarithms[near]
    return result


def run(lower, upper, table, series):
    stats = Counter()
    for n in range(lower, upper+1):
        counts = Counter()
        for s in (1, -1):
            seed = 0, -1, s
            values = [label(*advance(seed, word, 0, n)) for word in range(1 << n)]
            counts.update((x-1)//4 for x in values)
            stats["words"] += len(values)
            stats["negative"] += sum(x < 0 for x in values)
            logarithms = [table[x % MODULUS] for x in values]
            rectangular_checks(seed, n, values, logarithms, stats)
            for b in range(1, min(n, 6)+1):
                radius = 0 if b == 1 else b
                failures = 0
                for word, expected in enumerate(logarithms):
                    assert (reconstruct(logarithms, word, radius) - expected) % (1 << b) == 0
                    stats["reconstructed"] += 1
                    if n > b >= 2:
                        short = reconstruct(logarithms, word, radius-1)
                        failures += (short-expected) % (1 << b) != 0
                if n > b >= 2:
                    assert failures
                    stats["shortened errors"] += failures
        assert counts == coefficients(series, 4 << n)[0]
    print("Lengths and checks", lower, upper, dict(stats))


if __name__ == "__main__":
    powers = {pow(5, j, MODULUS): j for j in range(1 << BITS)}
    assert len(powers) == 1 << BITS
    series = factor((2 << 9)-1)
    run(1, 5, powers, series)
    run(6, 9, powers, series)
