"""Single-pole pure rows and finite low/high bit ranks of ternary transfers."""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

from primitive import multiply
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_primitive_orbits import tables
from quadratic_line_radius_strip_projection_bound import rank
from quadratic_line_radius_strip_singular_section import (
    lucas, normalized_phi, polar, terminal, unit_power,
)


def heights():
    w, h, r = 48, 69_860_000, 110_725_000
    lo2, hi2 = log_bounds(F(2))
    lo3, hi3 = log_bounds(F(3))
    assert 110_725_480 < h*lo3/hi2 < h*hi3/lo2 < 110_725_481
    assert r < 110_725_480
    assert 332_192_809 - (w + 110_730_944 + 774_905) - 1 >= 220_686_900
    assert 2**21 > 3**13
    top = (2**19 - 1)**2 + 3**13
    assert (top - 1)//8 < 2**36
    assert 3**13 < top < 3**26
    # The bidegrees are at most 4*3^(h-1). The cleared minor adds D times
    # the Y degree. Here D=3^h, W=2^(w+r), and t<2^r<D.
    precision = 332_192_800
    assert 110_725_482 + (w+r) + 110_725_483 < precision
    assert 110_725_481 + w + r < precision
    assert precision + 1 < 332_192_805
    assert 209_590_315*lo3/hi2 > 332_192_789
    k = 166_096_392
    assert 2*k + 5 <= 332_192_789
    print("Step bits, inner steps, rank exponent, precision exponent, U2 last index",
          w + 110_730_944 + 774_905, h, r, precision, k)


def centers():
    limit = 23_000
    prime, mark = tables(limit)
    for stages in ((1, 3, 5), (7, 9)):
        stats = Counter()
        for s in stages:
            B = 3**s
            start = B+13
            step = 9*256
            stop = min(start+4*step, limit+1, (8*256+1)*B+5)
            centers = list(range(start + (7*256-start) % step, stop, step))
            if s == 7:
                start = 9*B+13
                centers.extend(range(start + (7*256-start) % step, limit+1, step))
            for A in centers:
                assert A % 9 == 1 and A % 256 == 0
                for j in range(3):
                    scale = B*9**j
                    if scale+13 > A:
                        break
                    bits, M, J, _ = polar(A, s+2*j)
                    assert M % 256 == 0 and J < 256 and terminal(M, J) == 1
                    labels = [A-scale*t*t for t in range(1, isqrt((A-5)//scale)+1, 2)]
                    assert bits & 1 == sum(mark[label] for label in labels) % 2
                    stats["answers"] += 1
                    stats["ones"] += bits & 1
                    stats["dilated"] += j > 0
                    stats["visits"] += len(labels)
                    stats["primes"] += sum(prime[label] for label in labels)
                    stats["extra marks"] += sum(mark[label]-prime[label] for label in labels)
                stats["s"+str(s)] += 1
        assert all(stats["s"+str(s)] for s in stages)
        assert 0 < stats["ones"] < stats["answers"]
        print("Targeted terminal rows", dict(stats))
    mismatches = []
    for A in range(136, 6001, 144):
        bits, M, J, _ = polar(A, 3)
        answer = sum(mark[A-27*t*t] for t in range(1, isqrt((A-5)//27)+1, 2)) % 2
        assert (bits & terminal(M, J)).bit_count() % 2 == answer
        if bits & 1 != answer:
            mismatches.append(A)
    assert mismatches
    print("Conversion required in ordinary controls", len(mismatches), "first", mismatches[0])


def via_lucas(h, b, length):
    # Work upward, accumulating the actual exponent increase after each step.
    support = {0}
    for i in range(h):
        next_support = set()
        for j in support:
            previous = b*3**i + 8*j
            for k in range((length-1)//3**(h-i-1) - 3*j + 1):
                if lucas(3*previous+8*k, previous):
                    next_support.symmetric_difference_update((3*j+k,))
        support = next_support
    return sum(1 << j for j in support)


def finite_ranks():
    checks = 0
    for h, r in ((1, 1), (2, 3), (3, 4), (4, 5)):
        w = 3
        n = 2**r
        width = 2**(w+r-3)  # Retain only X exponents divisible by eight.
        columns = 2*n
        precision = columns * width
        unit = normalized_phi(h, precision-1)
        step = unit_power(unit, 2**w, precision-1)
        for start in (1, 11):
            rows = []
            table = unit_power(unit, start, precision-1)
            for k in range(n):
                base = start + 2**w*k
                size = min(precision, 64)
                assert table % 2**size == via_lucas(h, base, size)
                checks += size
                for low in range(width):
                    row = sum(((table >> (high*width+low)) & 1) << high
                              for high in range(columns))
                    rows.append(row)
                table = multiply(table, step) % 2**precision
            dimension = rank(rows)
            print("h, start, exponents, columns, observed rank", h, start, n, columns, dimension)
            assert dimension >= n
    print("Independent Lucas coefficient checks", checks)


if __name__ == "__main__":
    heights()
    centers()
    finite_ranks()
