"""Structural lower bounds on a denominator whose folded square occupies a short arc."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt

from quotient_rank import rank
from root_adaptive_norm import multiply
from root_mixed_price import M


def threshold(m, width, h, stabilizer):
    # The dependence may already involve fewer rows than the matrix rank.
    for r in range(1, width//stabilizer):
        if 2**r*(r*(width-r)+h) >= m:
            return r
    return width//stabilizer


def target():
    for h in (1, 2, 3, 4, 8, 16, 32, 64, 85, 122, 170, 7715):
        order = 1 if h == 1 else 1 << ((2*h).bit_length()-1)
        tests = [(threshold(M, width, h, min(order, width)), width)
                 for width in (1 << i for i in range(1, 21))]
        best = max(x for x, _ in tests)
        width = min(w for x, w in tests if x == best)
        clusters = max(r for r in range(20) if (r+1)*2*h*2**r < M)
        print("h, rank floor, width, excluded clusters of h+1", h, best, width, clusters)
    assert threshold(M, 16, 1, 1) == 16
    assert threshold(M, 1024, 122, 128) == 8
    assert threshold(M, 2048, 170, 256) == 7
    assert 31*32 < M//1024 and 32*33 >= M//1024


def rational_rank(rows):
    basis = {}
    for row in rows:
        vector = list(row)
        for j in range(len(vector)):
            if not vector[j]:
                continue
            if j not in basis:
                basis[j] = [Q(x, vector[j]) for x in vector]
                break
            vector = [x-vector[j]*y for x, y in zip(vector, basis[j])]
    return len(basis)


def census():
    counts = Counter()
    for m, bound in ((4, 4), (8, 1)):
        for b in product(range(-bound, bound+1), repeat=m):
            # Work at z^m=1/2. Clear one denominator of two in the square.
            square = multiply(b, b)+[0]
            g = [2*square[j]+square[j+m] for j in range(m)]
            counts["vectors"] += 1
            if not any(g) or sum(g) == 0 or any(g[m//2+1:]):
                continue
            odd = abs(sum(g))
            odd //= odd & -odd
            if sum(g) > 0 and isqrt(odd)**2 == odd:
                continue
            counts["short squares"] += 1
            degree = max(j for j, a in enumerate(g) if a)
            assert degree > 0
            order = 1 << (degree.bit_length()-1)
            if degree == 2 and g[1]:
                order = 1
            for i in range(1, m.bit_length()):
                width = 1 << i
                matrix = [b[j:j+width] for j in range(0, m, width)]
                real_rank = rational_rank(matrix)
                assert real_rank == rank(matrix, 65537)
                low = threshold(m, width, Q(degree, 2), min(width, order))
                assert real_rank >= low
                counts["ranks"] += 1
                counts["tight"] += real_rank == low
    print("short square census", dict(counts))


def determinant_examples():
    for b in ((1, 128, -4*32768, 2*8388608), (3, 384, 8*32768, -4*8388608)):
        m = len(b)
        c = 1 << 31
        b2 = multiply(b, b)+[0]
        g = [c*b2[j]+b2[j+m] for j in range(m)]
        assert not g[-1] and g[0]*g[1] != 0
        # Rank one at width four. The two-row radical product vanishes at all four roots.
        h = multiply(g, [(-1)**j*x for j, x in enumerate(b2)])
        relation = [x-(-1)**j*x for j, x in enumerate(h)]
        assert any(relation)
        for j in reversed(range(m, len(relation))):
            relation[j-m] += Q(relation[j], c)
        assert not any(relation[:m])
        assert rational_rank([b[:2], b[2:]]) == 2
    print("nonzero signed products vanishing at all conjugates", 2)


def product_spans():
    # Independent pair products can be certified by one specialization.
    for width, exponents, expected in ((16, (0, 1, 3, 7), 10), (16, (0, 1, 2, 3), 7)):
        columns = []
        for i, j in combinations_with_replacement(exponents, 2):
            wrap, s = divmod(i+j, width)
            columns.append([2**wrap*int(s == a) for a in range(width)])
        assert rational_rank(columns) == expected
    print("pair-product ranks", 10, 7)


if __name__ == "__main__":
    target()
    census()
    determinant_examples()
    product_spans()
