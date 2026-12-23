"""Characteristic-two hyperbola completion at powers of three."""

from math import isqrt
from time import process_time


def check_fixed_points():
    # Represent a polynomial over F_2 by its coefficient bits.
    checked = 0
    n = 65
    for q in (9, 27, 81):
        branch = range(1, q, 3)
        points = [(x, n * pow(x, -1, q) % q) for x in branch]
        roots = {x*x % q: x for x in branch}
        for a in range(q):
            for b in range(q):
                if a % 3 == b % 3 == 0:
                    continue
                difference = 0
                for x, y in points:
                    difference ^= 1 << ((a*x + b*y) % q)
                if a % 3:
                    u = roots.get(b * n * pow(a, -1, q) % q)
                    if u is not None:
                        difference ^= 1 << (2*a*u % q)
                # Vanishes at a primitive root iff divisible by 1+X^L+X^(2L).
                length = q // 3
                high = difference >> (2*length)
                assert difference == high ^ (high << length) ^ (high << (2*length))
                checked += 1
    print("Primitive frequency pairs", checked)


def trace(value, q):
    return value % (q // 3) == 0 and value % q != 0


def check_groups():
    checked = 0
    n = 65
    for s in range(2, 7):
        q = 3**s
        extent = q if s <= 4 else 35
        for h in range(1, s // 2 + 1):
            step = 3**h
            for x in range(extent):
                for y in range(extent):
                    groups = bytearray(step)
                    for u in range(1, q, 3):
                        # Multiply the phase by the unit n inside the trace.
                        groups[u % step] ^= trace(n*(2*u - x) - u*u*y, q)
                    for r in range(1, step, 3):
                        assert groups[r] == (x % step == r and trace(x*y - n, q))
                        checked += 1
    print("Grouped monomial checks", checked)


def floor_sum(count, modulus, slope, offset):
    """Sum floor((slope*k + offset)/modulus) over 0 <= k < count."""
    total = 0
    while True:
        quotient, slope = divmod(slope, modulus)
        total += quotient * count * (count - 1) // 2
        quotient, offset = divmod(offset, modulus)
        total += quotient * count
        count, offset = divmod(slope*count + offset, modulus)
        if not count:
            return total
        slope, modulus = modulus, slope


def check_rectangles():
    rectangles = nonzero = terms = 0
    for s in range(2, 8):
        q = 3**s
        for seed in range(1, 61):
            n = 1 + (2 + 3*(seed % 7)) * 2**(5 + 2*(seed % 3))
            x0, y0 = 2*(seed % 21) + 1, 31*seed % q
            alpha, beta = (1, 2, 5, 7)[seed % 4], 1 + seed % 12
            width, height = 1 + seed % 13, 1 + seed % 11
            xs = [x0 + alpha*j for j in range(width)]
            ys = [y0 + beta*k for k in range(height)]
            parity = 0
            n_inv, alpha_inv = pow(n, -1, q), pow(alpha, -1, q)
            for u in range(1, q, 3):
                t = u*u*n_inv % q
                slope = -t*beta*alpha_inv % q
                offset = (2*u - x0 - t*y0)*alpha_inv % q
                term = 0
                for modulus in (q, q // 3):
                    term += floor_sum(height, modulus, slope, offset)
                    term -= floor_sum(height, modulus, slope, offset - width)
                direct = sum(trace(2*u - x - t*y, q) for x in xs for y in ys)
                assert term % 2 == direct % 2
                parity ^= term % 2
                terms += 1
            pairs = sum(trace(x*y - n, q) for x in xs if x % 3 == 1 for y in ys)
            assert parity == pairs % 2
            nonzero += parity
            rectangles += 1
    print("Primitive traces, rectangles, nonzero", terms, rectangles, nonzero)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            bit = row & -row
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    return len(pivots)


def translated_sums(rows, width, height):
    q = len(rows)
    horizontal = []
    for row in rows:
        window = 0
        for _ in range(height):
            window ^= row
            row = (row >> 1) | ((row & 1) << (q - 1))
        horizontal.append(window)
    result = [0]*q
    for x in range(q):
        for j in range(width):
            result[x] ^= horizontal[(x + j) % q]
    return result


def check_ranks():
    for s in range(2, 7):
        q = 3**s
        labels = [1 + (2 + 3*i)*32 for i in range(min(12, q // 9)) if i % 4 != 1]
        rows = [0]*q
        for x in range(1, q, 3):
            for y in range(2, q, 3):
                if sum(trace(x*y - n, q) for n in labels) % 2:
                    rows[x] |= 1 << y
        raw = rank(rows)
        filtered = rank(translated_sums(rows, isqrt(q), 2*isqrt(q)))
        assert raw == filtered == 2*q // 9
        print("Modulus, labels, raw rank, translated rank", q, len(labels), raw, filtered)


if __name__ == "__main__":
    start = process_time()
    check_fixed_points()
    check_groups()
    check_rectangles()
    check_ranks()
    print("CPU seconds", process_time() - start)
