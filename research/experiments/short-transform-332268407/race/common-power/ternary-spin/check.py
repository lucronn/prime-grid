"""Small independent controls for primitive spin and reflected words."""

from itertools import product
from math import gcd, isqrt
import json


def factors(n):
    q = 2
    while q * q <= n:
        if n % q == 0:
            e = 0
            while n % q == 0:
                n //= q
                e += 1
            yield q, e
        q += 1
    if n > 1:
        yield n, 1


def jacobi(a, b):
    result = 1
    for q, e in factors(b):
        r = pow(a, (q - 1) // 2, q)
        result *= (-1 if r == q - 1 else r) ** e
    return result


def representations(n):
    for y in range(1, isqrt(n // 6) + 1):
        w = isqrt(n - 6 * y * y)
        if w * w + 6 * y * y == n and w > 0:
            yield w, y


def spin_checks():
    count = 0
    imprimitive = 0
    twists = 0
    for n in range(7, 65536, 24):
        square_radical = 1
        for q, e in factors(n):
            if e >= 2:
                square_radical *= q
        for w, y in representations(n):
            primitive = gcd(w, y) == 1
            assert jacobi(n, y) == primitive
            assert (gcd(y, square_radical) == 1) == primitive
            count += 1
            imprimitive += not primitive
        twists += 1
    for n in [7, 31, 127, 151]:
        original = list(representations(n))
        scaled = list(representations(n * 23**4))
        assert scaled == [(23**2 * w, 23**2 * y) for w, y in original]
        assert all(gcd(w, y) > 1 for w, y in scaled)
    return {"values": twists, "points": count, "imprimitive": imprimitive,
            "scaled_examples": 4}


def cyclic_rank(d):
    row = sum(1 << j for j in range(d) if gcd(2 * j + 1, d) == 1)
    pivots = {}
    for _ in range(d):
        vector = row
        while vector:
            index = vector.bit_length()
            if index not in pivots:
                pivots[index] = vector
                break
            vector ^= pivots[index]
        row = (row >> 1) | ((row & 1) << (d - 1))
    return len(pivots)


def rank_checks():
    checked = 0
    for d in range(1, 512, 2):
        if any(e > 1 for q, e in factors(d)):
            continue
        phi = sum(gcd(j, d) == 1 for j in range(d))
        assert cyclic_rank(d) == phi
        checked += 1
    return checked


def transpose(a):
    return tuple(zip(*a))


def multiply(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in transpose(b)) for row in a)


def word(signs):
    w = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for s in signs:
        w = multiply(((0, 0, 2), (1, s, 0), (1, -3 * s, 0)), w)
    return w


def reverse_checks():
    q = ((1, 0, 0), (0, 3, 0), (0, 0, 1))
    r = ((2, 0, 0), (0, -3, 3), (0, 3, 1))
    normals = [((0,), (1,), (0,)), ((3,), (1,), (0,)), ((3,), (1,), (6,))]
    checked = 0
    for k in range(2, 8):
        for signs in product([1, -1], repeat=k):
            w = word(signs)
            assert multiply(r, w) == multiply(transpose(word(signs[::-1])), r)
            for j in range(min(k, 3)):
                if any(s < 0 for s in signs[:j]):
                    continue
                changed = signs[:j] + (-signs[j],) + signs[j + 1:]
                other = word(changed)
                normal = normals[j]
                qv = multiply(q, normal)
                norm = multiply(transpose(normal), qv)[0][0]
                reflection = tuple(tuple(norm * (i == l) - 2 * v[0] * u[0]
                                         for l, u in enumerate(qv))
                                   for i, v in enumerate(normal))
                assert multiply(w, reflection) == tuple(
                    tuple(norm * x for x in row) for row in other)
                checked += 1
    return checked


print(json.dumps({"spin": spin_checks(), "squarefree_ranks": rank_checks(),
                  "reflection_quotients": reverse_checks()}, indent=2))
