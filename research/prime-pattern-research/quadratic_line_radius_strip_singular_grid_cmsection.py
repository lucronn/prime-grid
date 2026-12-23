"""Cost of explicit Lambert sections in a fixed shifted-square coefficient."""

from collections import Counter
from math import isqrt


def times_triangular(word, stride, degree):
    out = 0
    for j in range(isqrt(2*degree//stride)+1):
        out ^= word << (stride*j*(j+1)//2)
    return out & ((1 << (degree+1))-1)


def series_inputs(m):
    lambert = 0
    for d in range(1, isqrt(2*m)+1, 2):
        first = d*(d+1)//2
        terms = (m-first)//d+1
        lambert ^= (((1 << (d*terms))-1)//((1 << d)-1)) << first
    stable = 0
    for scale in (1, 2):
        for j in range(1, isqrt(m//scale)+1):
            stable |= 1 << (scale*j*j)
    return lambert, stable


def product(word, width, degree):
    stride = 1
    while stride < width:
        word = times_triangular(word, stride, degree)
        stride *= 2
    return word


def bit(packed, i):
    return packed[i//8] >> (i % 8) & 1


def section(packed, z, width, degree):
    reduced = sum(bit(packed, i) << j for j, i in
                  enumerate(range(z, degree+1, width)))
    return product(reduced, 2*degree//width, degree//width)


def mark(label):
    assert label % 8 == 7
    return sum(label % d == 0 for d in range(1, isqrt(label)+1, 2)) % 2


def witnesses(width, inverse, stats):
    used = Counter()
    for a in range(1, width):
        triangular = a*(a+1)//2
        count = 0
        for b in range(a):
            diff = triangular-b*(b+1)//2
            assert diff % width
            if inverse >> diff & 1:
                used[diff] += 1
                count += 1
        assert count % 2 == 1
        stats["triangular witnesses"] += 1
    for diff, count in used.items():
        divisors = sum((2*diff) % d == 0 for d in range(1, isqrt(2*diff)+1))
        assert count <= 2*divisors-int(isqrt(2*diff)**2 == 2*diff)


def census(h):
    stats = Counter()
    width = 1 << h
    m = 1 << (2*h+6)
    prefix = width*width
    lambert, stable = series_inputs(m)
    length = m//8+1
    numerator = product(lambert, width, m).to_bytes(length, "little")
    control = product(stable, width, m).to_bytes(length, "little")
    inverse = product(1, 2*m, m)
    initial = inverse & ((1 << prefix)-1)
    witnesses(width, initial, stats)
    for w in range(1, width, 4):
        minimum = (w*w-1)//8
        z = (-minimum) % width
        exact = section(numerator, z, width, m)
        guess = section(control, z, width, m)
        parent = prediction = wrong = 0
        combined = 0
        radius = isqrt(8*m-1)
        step = 4*width
        for y in range(w-((radius+w)//step)*step, radius+1, step):
            shift = (y*y-1)//8
            assert shift >= minimum and (m-shift) % width == z
            combined ^= inverse << (shift-minimum)
            index = (m-shift)//width
            direct = mark(8*m-y*y)
            assert direct == (exact >> index & 1)
            parent ^= direct
            prediction ^= exact >> index & 1
            wrong ^= guess >> index & 1
            stats["slots"] += 1
        assert prediction == parent
        assert combined & ((1 << prefix)-1) == initial
        stats["parents"] += 1
        stats["odd parents"] += parent
        stats["limit errors"] += wrong != parent
        for j in range(prefix):
            if not (initial >> j & 1):
                continue
            index = m-minimum-j
            stride = index & -index
            if stride < width:
                assert index > stride*(2*stride+1)
                stats["outside gap"] += 1
            else:
                edge = stride*(2*stride+1)
                if index <= edge:
                    observed = (lambert ^ stable) >> index & 1
                    assert observed == (index == edge)
                    stats["inside or at gap"] += 1
    print("Depth", h, dict(stats))
    return stats


if __name__ == "__main__":
    for d in [*range(10, 101, 10), 166_094_310]:
        residue = (pow(2, d, 121)-1) % 121
        assert residue % 11 == 0 and residue != 0
    for depth in (166_096_398, 2*(166_094_310-3)):
        floor = depth//2-1-131_072-(depth+16)//16
        print("Width bits, exclusive lower bound exponent", depth, floor)
    stats = sum((census(h) for h in range(2, 7)), Counter())
    assert stats["limit errors"] and stats["inside or at gap"]
    print("Total", dict(stats))
