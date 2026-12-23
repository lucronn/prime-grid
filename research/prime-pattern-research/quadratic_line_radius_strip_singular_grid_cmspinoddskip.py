"""Normalized prime powers on binary addresses and local strike functions."""

from collections import Counter
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import (
    act, neighbors, pair, physical, shell, signed,
)


def lowbit(n):
    return n & -n


def polynomial_orders():
    previous, current = 1, 3
    for j in range(1, 2049):
        expected = lowbit(j*(j+1))//2
        assert lowbit(current ^ 1).bit_length()-1 == expected
        difference = current ^ previous
        assert lowbit(difference).bit_length()-1 == lowbit(j)
        if j == lowbit(j):
            assert difference == 1 << j
        previous, current = current, (current << 1) ^ previous
    print("Two orders and power-of-two differences", 2048)


def action(rows, word):
    return sum(((row & word).bit_count() % 2) << i for i, row in enumerate(rows))


def relation(rows, state):
    """Minimal annihilator on one vector, with bit j denoting power j."""
    pivots = {}
    chain = []
    while True:
        pivot, poly = state, 1 << len(chain)
        while pivot:
            j = pivot.bit_length()-1
            if j not in pivots:
                pivots[j] = pivot, poly
                break
            other, coeff = pivots[j]
            pivot ^= other
            poly ^= coeff
        if not pivot:
            return poly, chain
        chain.append(state)
        state = action(rows, state)


def reduce_poly(poly, modulus):
    while poly.bit_length() >= modulus.bit_length():
        poly ^= modulus << (poly.bit_length()-modulus.bit_length())
    return poly


def square(poly):
    return sum(1 << (2*i) for i in range(poly.bit_length()) if poly >> i & 1)


def consecutive(j, modulus):
    # U_0=0, U_1=1, U_{n+1}=z U_n+U_{n-1}. Return U_j and U_{j+1}.
    a, b = 0, reduce_poly(1, modulus)
    for bit in bin(j)[2:]:
        u, v = square(a), square(b)
        middle = reduce_poly(u ^ v, modulus)
        if bit == "0":
            a, b = reduce_poly(u << 1, modulus), middle
        else:
            a, b = middle, reduce_poly(v << 1, modulus)
    return a, b


def evaluate(poly, chain):
    result = 0
    for i, vector in enumerate(chain):
        if poly >> i & 1:
            result ^= vector
    return result


def local(p, q):
    # Normalize the center to 1 modulo q. Use lattice coordinates on the shell.
    # All residues in lattice coordinates occur since its determinant is a unit.
    points = [(a, b, c) for a in range(q) for b in range(q) for c in range(q)
              if (pair((a, b, c), (a, b, c))-2) % q == 0]
    index = {v: i for i, v in enumerate(points)}
    inv = pow(signed(p), -1, q)
    rows = []
    state = 0
    for i, v in enumerate(points):
        entry = 0
        for matrix in neighbors(p, 1):
            out = tuple(value*inv % q for value in act(matrix, v))
            entry ^= 1 << index[out]
        rows.append(entry)
        if (2-physical(v)[1]**2) % q:
            state |= 1 << i
    poly, chain = relation(rows, state)
    prev, curr = state, state ^ action(rows, state)
    for j in range(1, 65):
        a, b = consecutive(j, poly)
        assert evaluate(a ^ b, chain) == curr
        assert evaluate(reduce_poly(a << 1, poly), chain) == curr ^ prev
        prev, curr = curr, action(rows, curr) ^ prev
    result = []
    for exponent in (1 << 20, 1150000):
        a, b = consecutive(exponent, poly)
        mismatch = evaluate(a ^ b, chain) ^ state
        struck = evaluate(reduce_poly(a << 1, poly), chain)
        result.append((mismatch.bit_count(), struck.bit_count()))
    if q == 11:
        assert poly == 2 and not any(sum(item) for item in result)
    print("Local", p, q, len(points), hex(poly), result)


def dyadic(p):
    # Simultaneously evaluate all single-coordinate indicator functions modulo 16.
    modulus = 16
    inv = pow(signed(p), -1, modulus)
    matrices = neighbors(p, 1)
    start = (1, 0, 0)
    addresses = {start: 0}
    points = [start]
    images = []
    for v in points:
        row = []
        for matrix in matrices:
            out = tuple(value*inv % modulus for value in act(matrix, v))
            if out not in addresses:
                addresses[out] = len(points)
                points.append(out)
            row.append(addresses[out])
        images.append(row)

    def apply(state):
        output = []
        for row in images:
            word = 0
            for i in row:
                word ^= state[i]
            output.append(word)
        return output

    initial = [1 << (physical(v)[1] % modulus) for v in points]
    state = initial
    nil = None
    for power in range(1, 17):
        state = apply(state)
        if not any(state):
            nil = power
            break
    assert nil is not None
    prev = initial
    curr = [a ^ b for a, b in zip(initial, apply(initial))]
    for j in range(1, 65):
        if lowbit(j*(j+1)) >= 2*modulus:
            assert curr == initial
        if lowbit(j) >= modulus:
            assert prev == curr
        prev, curr = curr, [a ^ b for a, b in zip(prev, apply(curr))]
    print("Dyadic", p, len(points), nil)


def direct():
    stats = Counter()
    for p in (3, 11, 13, 19):
        for y in (2, 4, 8):
            for exponent in (1, 2, 4):
                radius = y*p**exponent
                if radius > 800:
                    continue
                points = [physical(v)[1] for v in shell(radius)]
                previous = [signed(p)*physical(v)[1] for v in shell(radius//p)]
                for bits in (2, 3, 4, 5):
                    mod = 1 << bits
                    for strike in (1, 7, 17):
                        def histogram(values, extra):
                            out = 0
                            for x in values:
                                n = 2*radius**2-x*x
                                if n % 5 in (2, 3) and gcd(n, strike*extra) == 1:
                                    out ^= 1 << (x % mod)
                            return out
                        struck = histogram(points, p)
                        assert struck == histogram(points, 1) ^ histogram(previous, 1)
                        if exponent >= mod and strike == 1:
                            assert struck == 0
                        stats["comparisons"] += 1
                        stats["nonzero"] += bool(struck)
    print("Integer powers", dict(stats))


if __name__ == "__main__":
    polynomial_orders()
    direct()
    for prime in (3, 11, 13, 19):
        dyadic(prime)
        for strike in (7, 11, 17):
            if prime != strike:
                local(prime, strike)
