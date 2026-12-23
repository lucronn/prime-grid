"""Arithmetic controls for bilateral positive-slope queries over F_2."""

from collections import Counter
from math import isqrt


def address(t):
    return (t*t - 1)//8


def product(m, a, limit):
    """Normalized bilateral series through x^limit, packed one bit per term."""
    if limit < 0:
        return 0
    bits = 1
    mask = (1 << (limit + 1)) - 1
    for first in (4*m, 2*m - a, 2*m + a):
        for shift in range(first, limit + 1, 4*m):
            bits ^= (bits << shift) & mask
    return bits


def dilate(bits, stride, offset):
    result = 0
    while bits:
        index = (bits & -bits).bit_length() - 1
        result |= 1 << (offset + stride*index)
        bits &= bits - 1
    return result


def series_checks():
    stats = Counter()
    for r in range(7):
        n = 1 << r
        top = address(2*n - 1)
        for d in range(r + 1):
            m = 1 << d
            for a in range(1, 2*m, 2):
                tau = address(a)
                expected = sum(1 << address(t) for t in range(1, 2*n, 2)
                               if (address(t) - tau) % m == 0)
                left = sum(1 << address(t) for t in range(a, 2*n, 4*m))
                right = sum(1 << address(t) for t in range(4*m-a, 2*n, 4*m))
                limit = (top - tau)//m
                packed = product(m, a, limit)
                assert expected == left ^ right == dilate(packed, m, tau)
                assert packed.bit_count() == n//m
                shift = 2*m - a
                even = product(2*m, a, limit//2)
                odd = product(2*m, 4*m-a, (limit-shift)//2)
                assert packed == dilate(even, 2, 0) ^ dilate(odd, 2, shift)
                opposite = sum(1 << address(4*m*j-a) for j in range(-n, n+1)
                               if abs(4*m*j-a) < 2*n)
                assert opposite == expected
                stats["addresses"] += 1
                stats["normalized coefficients"] += limit + 1
                stats["wrong without reflection"] += left != expected
                stats["wrong twice bilateral"] += (opposite ^ dilate(packed, m, tau)) != expected
    print("product checks", dict(stats))


def euler_power(limit):
    """Euler's pentagonal theorem, E^27 = E E_2 E_8 E_16."""
    mask = (1 << (limit + 1)) - 1
    bits = 1
    for scale in (1, 2, 8, 16):
        result = bits
        j = 1
        while scale*j*(3*j-1)//2 <= limit:
            for sign in (-1, 1):
                shift = scale*j*(3*j+sign)//2
                result ^= (bits << shift) & mask
            j += 1
        bits = result
    return bits


def section(bits, step, target):
    return sum(((bits >> i) & 1) << (i//step)
               for i in range(target % step, target + 1, step))


def positive_parity(value):
    count = 0
    for y in range(1, isqrt(value//8) + 1, 2):
        square = value - 8*y*y
        x = isqrt(square)
        count += x % 2 and x*x == square
    return count % 2


def check_points():
    stats = Counter()
    bits = euler_power(1 << 19)
    for k in (4, 5):
        x = 1 << (2*k + 1)
        square = (x - 1)**2
        for u in range(1, 12, 2):
            delta = x*u*u
            h = (square - 9 - delta)//8
            common = section(bits, x, h)
            points = {address(t): positive_parity(square - delta*t*t)
                      for t in range(1, isqrt((square - 9)//delta) + 1, 2)}
            for d in range(6):
                m = 1 << d
                for a in range(1, 2*m, 2):
                    tau = address(a)
                    direct = sum(bit for i, bit in points.items() if (i-tau) % m == 0) % 2
                    index = h//x - u*u*tau
                    found = 0
                    if index >= 0:
                        reduced = section(common, m, index)
                        high = index//m
                        series = product(m, a, high//(u*u))
                        for j in range(high//(u*u) + 1):
                            found ^= (series >> j) & (reduced >> (high-u*u*j)) & 1
                    assert found == direct
                    stats["queries"] += 1
                    stats["empty"] += index < 0
                    stats["odd"] += found
    print("positive points", dict(stats))


def recovery():
    parents = [1]
    nodes = 0
    for d in range(13):
        m = 1 << d
        children = []
        for a in parents:
            b = 4*m - a
            assert address(b) - address(a) == m*(2*m - a)
            assert (address(b) ^ address(a)) % (2*m) == m
            children.extend((a, b))
            nodes += 1
        parents = children
    inverse = {address(t) % 8192: t for t in parents}
    assert len(inverse) == 8192
    for t in range(1, 16384, 2):
        assert inverse[address(t) % 8192] == t

    masks = queries = 0
    for marks in range(256):
        if marks.bit_count() % 2 == 0:
            continue
        a = 1
        for m in (1, 2, 4):
            b = 4*m - a
            restricted = sum((marks >> j) & 1 for j in range(8)
                             if (address(2*j+1) - address(b)) % (2*m) == 0)
            if restricted % 2:
                a = b
            queries += 1
        assert (marks >> (a//2)) & 1
        masks += 1
    print("internal nodes, inversions, odd masks, recovery calls", nodes, len(inverse), masks, queries)


if __name__ == "__main__":
    series_checks()
    check_points()
    recovery()
