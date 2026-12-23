"""Polynomial trace recurrence checked against independently enumerated signed pairs."""

from functools import cache
from math import isqrt
import json


def multiply(first, second):
    result = 0
    while second:
        bit = second & -second
        result ^= first << (bit.bit_length() - 1)
        second ^= bit
    return result


def product(first, second, size):
    return multiply(first, second) & ((1 << size) - 1)


def inverse(series, size):
    assert series & 1
    answer = 1
    length = 1
    while length < size:
        length *= 2
        answer = product(series, multiply(answer, answer), length)
    return answer & ((1 << size) - 1)


def power(series, exponent, size):
    if exponent < 0:
        series, exponent = inverse(series, size), -exponent
    answer = 1
    while exponent:
        if exponent & 1:
            answer = product(answer, series, size)
        series = product(series, series, size)
        exponent >>= 1
    return answer


def section(series):
    answer = 0
    while series:
        bit = series & -series
        index = bit.bit_length() - 1
        if not index % 2:
            answer |= 1 << (index // 2)
        series ^= bit
    return answer


@cache
def delta(size):
    return sum(1 << (n * n) for n in range(1, isqrt(size - 1) + 1, 2))


@cache
def euler(size):
    result = 1
    for n in range(1, size):
        result ^= (result << n) & ((1 << size) - 1)
    return result


def substitute(polynomial, argument, size):
    answer = 0
    for index in range(polynomial.bit_length() - 1, -1, -1):
        answer = product(answer, argument, size) ^ ((polynomial >> index) & 1)
    return answer


def add_binomial(row, base, degree, stride, height, coefficient):
    # Multiply by Z^base * (1 + Z^stride t^height)^degree.
    subset = degree
    while True:
        row[base + stride * subset] ^= coefficient << (height * subset)
        if not subset:
            break
        subset = (subset - 1) & degree


def advance(denominator, numerator):
    d = 2 * len(numerator)
    new_p = [0] * (d + 1)
    for k, value in enumerate(denominator):
        add_binomial(new_p, k, d // 2 - k, 2, d - 1, value)
    odd_product = [0] * (d // 2)
    for k, lhs in enumerate(numerator):
        for j in range(1 - k % 2, len(denominator), 2):
            odd_product[(j + k) // 2] ^= multiply(lhs, denominator[j])
    new_n = [0] * d
    for k, value in enumerate(odd_product):
        add_binomial(new_n, k, d - 1 - 2 * k, 1, d - 1, value)
    source = new_p.copy()
    for k in range(1, d, 2):
        source[k + 1] ^= new_p[k] << (d - 1)
    assert source[d] == 0
    for k in range(d):
        new_n[k] = section(new_n[k]) ^ (source[k] << (d // 2))
    return new_p, new_n


def branch(d, a, size):
    shift = (a * a - 1) // (8 * d)
    stop = size + shift
    pairs = 0
    for index in range(-shift, size):
        number = a * a + 8 * d * index
        parity = 0
        for factor in range(1, isqrt(number - 1) + 1, 2):
            if number % factor == 0 and factor % (4 * d) not in (a, 4 * d - a):
                parity ^= 1
        pairs |= parity << (index + shift)
    lambert = 0
    for residue in (a, 4 * d - a):
        for factor in range(residue, 2 * stop, 4 * d):
            for index in range((factor - 1) // 2, stop, factor):
                lambert ^= 1 << index
    w = product(lambert, power(euler(stop), -12, stop), stop)
    radius = 2 + isqrt(stop // (2 * d))
    theta = 0
    for k in range(-radius, radius + 1):
        degree = 2 * d * k * k + a * k
        if degree < stop:
            theta ^= 1 << degree
    z = product(pairs, product(w, inverse(theta, stop), stop), stop)
    assert z % (1 << (shift + 1)) == 0
    return w % (1 << size), z >> shift, pairs


def combine_branches(values, size):
    denominator, numerator = [1], []
    for w, z in values:
        p, n = denominator, numerator
        denominator, numerator = p + [0], n + [0]
        for j, value in enumerate(p):
            denominator[j + 1] ^= product(value, w, size)
            numerator[j] ^= product(value, z, size)
        for j, value in enumerate(n):
            numerator[j + 1] ^= product(value, w, size)
    return denominator, numerator


def check_jump(history, final_level, bits):
    k = (final_level + bits) // 2
    steps = final_level - k
    mask = (1 << (1 << bits)) - 1
    p, n = history[k]
    final_p, final_n = history[final_level]
    assert [v & mask for v in final_p] == [v & mask for v in p] + [0] * (len(final_p) - len(p))
    expanded = n
    for _ in range((1 << steps) - 1):
        out = [0] * (len(expanded) + len(p) - 1)
        for j, a in enumerate(expanded):
            for h, b in enumerate(p):
                out[j + h] ^= multiply(a, b)
        expanded = out
    for _ in range(steps):
        expanded = [section(value) for value in expanded[1::2]]
    projected = [value & mask for value in expanded] + [0] * (len(final_n) - len(expanded))
    assert [value & mask for value in final_n] == projected


def verify_levels(size=96):
    p, n = [1, 1], [0]
    history = [(p, n)]
    rows = []
    old = {1: (1, 0)}
    for i in range(1, 7):
        d = 1 << i
        p, n = advance(p, n)
        history.append((p, n))
        for bits in range(1, i):
            check_jump(history, i, bits)
        direct = {}
        for a in range(1, 2 * d, 2):
            w, z, pairs = branch(d, a, 2 * size)
            b = min(a, 2 * d - a)
            old_w, old_z = old[b]
            rhs = product(power(delta(size), d // 2, size), w ^ old_w, size)
            rhs ^= section(product(w, old_z, 2 * size))
            assert z % (1 << size) == rhs, (i, a)
            direct[a] = (w, z)
            if a == 1:
                target = pairs
        old = direct
        direct_p, direct_n = combine_branches(direct.values(), size)
        assert direct_p == [substitute(v, delta(size), size) for v in p]
        assert direct_n == [substitute(v, delta(size), size) for v in n]
        for k, value in enumerate(p):
            assert value % (1 << (k * (k - 1) // 2)) == 0
        for k, value in enumerate(n):
            assert value % (1 << (1 + k * (k - 1) // 2)) == 0

        # The universal principal-branch factors apply through q^(d-1).
        y = product(3, power(euler(d), 12, d), d)
        answer = 0
        for coefficient in reversed(direct_n):
            answer = product(answer, y, d) ^ (coefficient % (1 << d))
        answer = product(answer, product(3, power(euler(d), 9, d), d), d)
        assert answer == target % (1 << d)
        rows.append({"level": i, "branches": d, "series_precision": size, "jumps": i - 1,
                     "numerator_terms": sum(v.bit_count() for v in n)})
    return rows


def scale():
    final_level = 332_192_808 - 3
    bits = 28

    def last_index(i):
        limit = 1 << (bits + final_level - i)
        return min((1 << i) - 1, (1 + isqrt(1 + 8 * (limit - 2))) // 2)

    # The two competing upper bounds cross at approximately (final_level+bits+1)/3.
    crossing = (bits + final_level + 1) // 3
    assert 3 * crossing <= bits + final_level + 1 < 3 * (crossing + 1)
    return {"final_level": final_level, "last_numerator_index_at_top": last_index(final_level),
            "width_crossing_level": crossing}


if __name__ == "__main__":
    print(json.dumps({"levels": verify_levels(), "scale": scale()}, indent=2))
