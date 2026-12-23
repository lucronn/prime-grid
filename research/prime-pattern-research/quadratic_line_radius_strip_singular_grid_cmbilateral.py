"""Check reflection, Laurent completion and complementary rational cuts."""
from collections import Counter
from fractions import Fraction
from functools import cache

from quadratic_line_radius_strip_singular_grid_cmcutpair import logarithmic, times_y
from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph, mobius
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply
from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, eigenpair, mult, power, scaled_table, translate,
)

BITS = 32
MASK = (1 << BITS)-1
INVERSION = MASK-1


def product(x, y):
    return mult(x, y, MASK)


def inverse(x):
    return power(x, 3*BITS-1, BITS)


def conjugate(x):
    return x[0] ^ x[1], x[1]


def compose(x, z):
    value = 0
    for j in reversed(range(BITS)):
        value = multiply(value, z, MASK) ^ ((x >> j) & 1)
    return value


def sigma(x):
    return compose(x, INVERSION)


@cache
def root(index):
    return eigenpair(index, BITS, scaled_table(95, BITS))


def residue(index):
    return index.numerator*pow(index.denominator, -1, BITS) % BITS


def valuation(pair):
    union = pair[0] | pair[1] | (1 << BITS)
    return (union & -union).bit_length()-1


def reflections():
    # The third root at zero has series u = X + u^3.
    small = 12
    for _ in range(BITS//2):
        small = 12 ^ multiply(small, multiply(small, small, MASK), MASK)
    assert compose(12, small ^ 2) == 12
    stats = Counter()
    for sub in (2, INVERSION, small ^ 2):
        for start in (-1, 0, 1):
            for conjugate_flag in (False, True):
                for reciprocal in (False, True):
                    ratios = []
                    for i in range(16):
                        other = tuple(compose(p, sub) for p in root(i))
                        if conjugate_flag:
                            other = conjugate(other)
                        expected = other if reciprocal else inverse(other)
                        ratios.append(product(root((start-i) % BITS), expected))
                    trial = ratios[0]
                    step = product(ratios[1], inverse(trial))
                    errors = []
                    for ratio in ratios:
                        errors.append(valuation(add(ratio, trial)))
                        trial = product(trial, step)
                    stats[min(errors[2:8]), min(errors[8:])] += 1
    assert stats[BITS, BITS] == 1
    for i in range(BITS):
        dual = conjugate(tuple(map(sigma, root(i))))
        assert product(root(BITS-1-i), dual) == (times_y(1, 2*i+1, BITS), 0)
    print("Orders on first and fresh indices", dict(stats))


def blocks():
    checked = 0
    for h in range(2, 8):
        rows = mobius(h)
        size = 1 << h
        destinations = []
        for i in range(size//2):
            (u, a), (v, b) = rows[i]
            (u2, a2), (v2, b2) = rows[i+size//2]
            assert (u, v, (a+size) % (2*size), b) == (u2, v2, a2, b2)
            destinations.extend([u, v])
            checked += 1
        assert sorted(destinations) == list(range(size))
    print("Paired blocks", checked)


@cache
def half(start, sign):
    out = {0: 1}
    for j in range(BITS//2):
        i = start+j if sign == 1 else start-1-j
        g = root(i % BITS)
        if sign < 0:
            g = inverse(g)
        slope = 2*j+1
        terms = (1, g[1] << slope, product(g, conjugate(g))[0] << (2*slope))
        new = Counter()
        for k, x in out.items():
            for l, y in enumerate(terms):
                if y & MASK:
                    new[k+sign*l] ^= multiply(x, y, MASK)
        out = {k: x for k, x in new.items() if x}
    return out


@cache
def completed(start):
    out = Counter()
    for k, x in half(start, 1).items():
        for j, y in half(start, -1).items():
            out[k+j] ^= multiply(x, y, MASK)
    return {k: x for k, x in out.items() if x}


def order(j):
    return (j*j+1)//2


@cache
def normalized(start, j):
    f = completed(start)
    assert f[j] & -f[j] == 1 << order(j)
    return multiply(f[j] >> order(j), inverse((f[0], 0))[0], 65535)


def coefficient_grid():
    d = [1]
    for i in range(BITS):
        even = d[-1]
        d.append(multiply(even, normalized(i, 1), 65535))
        d.append(multiply(even, normalized(i, 2), 65535))
    stats = Counter()
    for i in range(BITS):
        for j in range(-5, 6):
            expected = multiply(d[2*i], normalized(i, j), 65535)
            assert expected == d[(2*i+j) % 64]
            stats["position shifts"] += 1
    for k in range(64):
        assert d[-k % 64] == times_y(sigma(d[k]), -order(k), 16)
        stats["reflections"] += 1
        for m in (2, 4, 8, 16):
            assert (d[k] ^ d[(k+2*m) % 64]) & ((1 << m)-1) == 0
            stats["periods"] += 1
    print("Coefficient grid", dict(stats), "even origins", [hex(d[2*m]) for m in (1, 2, 4, 8, 16)])


def tail(start, n):
    return sum_xor(power(root((start+j) % BITS), n, BITS)[1] << ((2*j+1)*n)
                   for j in range(BITS) if (2*j+1)*n < BITS) & MASK


def sum_xor(values):
    out = 0
    for value in values:
        out ^= value
    return out


def rational_cuts():
    stats = Counter()
    walks = closed_walks(graph(4), 13)
    for n in (1, 3, 5, 7, 9, 13):
        assert translate(logarithmic(completed(0), n, BITS)) == walks[n]
        stats["walk slots"] += BITS
        for x in range(n):
            i = residue(Fraction(x, n))
            a = completed(i)
            assert logarithmic(a, n, BITS) == tail(i, n)
            assert logarithmic(half(i, 1), n, BITS) == tail(i, n)
            expected = times_y(sigma(tail(-i, n)), 2*x, BITS)
            assert logarithmic(a, -n, BITS) == expected
            assert logarithmic(half(i, 1), -n, BITS) == 0
            stats["lost negative"] += bool(expected)
            if x:
                other = (tail(1-i, n) << (2*(n-x))) & MASK
                minus = logarithmic(completed((i-1) % BITS), -n, BITS)
                assert sigma(other) == ((minus << (2*(n-x))) & MASK)
                wrong = logarithmic(a, -n, BITS) << (2*(n-x))
                stats["wrong center"] += sigma(other) != (wrong & MASK)
                slots = translate(other)
                reversed_slots = translate(sigma(other))
                assert all((slots >> j ^ reversed_slots >> (-j % BITS)) & 1 == 0
                           for j in range(BITS))
                stats["complement slots"] += BITS
    assert stats["wrong center"]
    print("Rational cuts", dict(stats))


if __name__ == "__main__":
    blocks()
    reflections()
    coefficient_grid()
    rational_cuts()
