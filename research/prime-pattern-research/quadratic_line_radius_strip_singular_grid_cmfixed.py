"""Fixed-point class products and moments via the two local modular equations."""

from collections import Counter
from functools import cache
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmcheck import (
    LIMIT, MASK, hilbert, multiply, powers, trace_polynomial,
)
from quadratic_line_radius_strip_singular_grid_cmfold import indices
from quadratic_line_radius_strip_singular_grid_cmhecke import apply, solve


def exponents(polynomial):
    while polynomial:
        bit = polynomial & -polynomial
        yield bit.bit_length()-1
        polynomial ^= bit


@cache
def local(p, a):
    """[Z^a] X Z^p / ((1+XZ)^(p+1)+XZ^p) via formal division."""
    if a < p:
        return 0
    value = 2 if a == p else 0
    for j in range(1, min(a, p+1)+1):
        if j & ~(p+1) == 0:
            value ^= local(p, a-j) << j
    return value ^ (local(p, a-p) << 1)


@cache
def all_targets(u, a):
    if u == 1:
        return 1 << a
    p = 3 if u % 3 == 0 else 5
    assert u % p == 0
    value = 0
    for k in exponents(all_targets(u//p, a)):
        value ^= local(p, k)
    if u % (p*p) == 0:
        value ^= all_targets(u//(p*p), a)
    return value


def moments(u, d, cyclic=False):
    word = 0
    for a in range(1, LIMIT//(d-1)+1):
        image = all_targets(u, a)
        if cyclic:
            # Möbius inversion over square divisors.
            for g in (3, 5, 15):
                if u % (g*g) == 0:
                    image ^= all_targets(u//(g*g), a)
        for k in exponents(image):
            word ^= 1 << (d*a-k)
    return word & MASK


def product(u, d):
    if u == 1:
        return 1 | (1 << (d-1))
    assert u in (3, 5)
    value = 1
    for _ in range(u+1):
        value ^= value << (d-1)
    return value ^ (1 << (d*u-1))


def census(first, last):
    stats = Counter()
    for m in range(first, last+1):
        d = (m & -m)*2
        u = 2*m//d
        rest = u
        for p in (3, 5):
            while rest % p == 0:
                rest //= p
        if rest != 1:
            continue
        fixed = primitive = 1
        for x in range(1, isqrt(8*m)+1, 2):
            label = 8*m-x*x
            factor, _ = trace_polynomial(label, stats)
            fixed = multiply(fixed, factor)
            primitive = multiply(primitive, hilbert(label))
            stats["labels"] += 1
        if u in (1, 3, 5):
            assert fixed == product(u, d), (m, u, d)
            stats["products"] += 1
        word = powers(fixed)
        assert word == moments(u, d), (m, u, d)
        stats["indices"] += 1
        stats["moments"] += LIMIT
        stats["ones"] += word.bit_count()
        if u % 9 == 0 or u % 25 == 0:
            stats["noncyclic indices"] += 1
            stats["cyclic errors"] += (word ^ moments(u, d, cyclic=True)).bit_count()
        if d != 2:
            stats["even indices"] += 1
            stats["odd part errors"] += (word ^ moments(u, 2)).bit_count()
        stats["primitive errors"] += (word ^ powers(primitive)).bit_count()
    print(first, last, dict(stats))
    return stats


def leading_gaps():
    answers = solve(257, 1031)
    for s, layer in sorted(indices().items()):
        if s > 11:
            break
        length = 1 << (s-4)
        top = 8*length+7
        required = 8*((length+25)//26)
        assert layer[-1] == 2*length+1
        combined = apply(answers, sum(1 << i for i in layer))
        gaps = []
        for word in (answers[layer[-1]], combined):
            assert word.bit_length() == top+1
            rest = word ^ (1 << top)
            assert rest
            gap = top+1-rest.bit_length()
            assert gap >= required
            gaps.append(gap)
        print("Layer, i, required, individual and combined gaps", s, layer[-1], required, *gaps)


if __name__ == "__main__":
    total = census(1, 32)+census(33, 128)
    for control in ("cyclic errors", "odd part errors", "primitive errors"):
        assert total[control]
    print("Total", dict(total))
    leading_gaps()
