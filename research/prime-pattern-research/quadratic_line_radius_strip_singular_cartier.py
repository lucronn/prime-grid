"""Cartier sections on ratios of successive ternary substitutions."""

from collections import Counter
from functools import cache
from math import isqrt

from quadratic_line_radius_strip_primitive_orbits import tables
from quadratic_line_radius_strip_singular_section import parameters


def sections(h):
    zero = (0,)*(h+1)
    start = frozenset((zero,))
    unit = frozenset(((1,)*(h+1),))

    @cache
    def expand(powers):
        lower = []
        odd_after = 0
        for i in range(h, -1, -1):
            lower.append(powers[i]//2 + odd_after)
            odd_after += powers[i] % 2
        terms = [tuple(reversed(lower))]
        for i in range(1, h+1):
            if powers[i] % 2:
                terms += [term[:i] + (term[i]+2,) + term[i+1:] for term in terms]
        return tuple(terms)

    @cache
    def split(state, exponent_bit):
        children = set(), set()
        for powers in state:
            if exponent_bit:
                powers = tuple(i+1 for i in powers)
            children[powers[0] % 2].symmetric_difference_update(expand(powers))
        return tuple(map(frozenset, children))

    def coefficient(a, b):
        state = start
        while a and state:
            state = split(state, b % 2)[a % 2]
            a //= 2
            b //= 2
        return int(b == 0 and zero in state)

    @cache
    def count(state, limit):
        if limit <= 0 or not state:
            return int(limit == 0 and zero in state)
        even, odd = split(state, 0)
        return count(even, limit//2) + count(odd, (limit-1)//2)

    def support(limit):
        return count(unit, limit)

    return coefficient, support, expand, split


def verify_counts():
    n = 2**18
    expected = [(20, 20), (18_646_985, 18_654_200),
                (14_268_080_772, 14_268_315_684), (584_886_310_443, 584_889_070_838)]
    for h, pair in enumerate(expected, 1):
        m = 3**h
        _, support, expand, split = sections(h)
        # The two real endpoints have a fractional part at least 1/16 in J.
        sizes = [support(m + 8*(m*n*(n-1)//2 + m*3**13//den)) for den in (16, 8)]
        assert tuple(sizes) == pair
        print("h, counts, monomials, split states", h, sizes,
              expand.cache_info().currsize, split.cache_info().currsize)


def check_rows():
    _, mark = tables(9000)
    stats = Counter()
    for h in (1, 3, 5):
        B = 3**h
        coefficient, _, _, _ = sections(h)
        for center in range(1792, min(9001, B*(1+8*256)+5), 2304):
            L, M, J = parameters(center, B)
            assert M % 256 == 0 and J < 256
            truth = sum(mark[center-B*t*t] for t in range(1, isqrt((center-5)//B)+1, 2)) % 2
            assert coefficient(L-5, M+1) == truth
            stats["rows"] += 1
            stats["ones"] += truth
            stats["longest input"] = max(stats["longest input"], (M+1).bit_length())
    assert 0 < stats["ones"] < stats["rows"]
    print("Two-input checks", dict(stats))


if __name__ == "__main__":
    verify_counts()
    check_rows()
