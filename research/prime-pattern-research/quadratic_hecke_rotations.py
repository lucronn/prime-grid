"""Independent finite controls for the normalized quaternion action at three."""

from collections import Counter
from itertools import product
from time import process_time

import numpy as np

from quadratic_gaussian import norm_pairs


def rotation(point, axis, sign, modulus):
    """Coordinate order e, b, d. Move b or d with e."""
    e = point[0]
    moved = point[axis]
    inv = pow(3, -1, modulus)
    result = list(point)
    result[0] = (-e-8*sign*moved)*inv % modulus
    result[axis] = (sign*e-moved)*inv % modulus
    return tuple(result)


def lift(b, d, modulus):
    # e=1+4g, g+2g^2=-(b^2+d^2). Fixed-point iteration gains a bit.
    g = 0
    for _ in range(modulus.bit_length()):
        g = -(b*b+d*d+2*g*g) % modulus
    assert (g+2*g*g+b*b+d*d) % modulus == 0
    return (1+4*g) % modulus, b, d


def dyadic_checks():
    total = 0
    for h in range(1, 5):
        s = 1 << h
        modulus = 4*s
        points = [lift(b, d, modulus) for b, d in product(range(modulus), repeat=2)]
        edges = []
        for point in points:
            neighbors = []
            for axis, sign in product((1, 2), (-1, 1)):
                image = rotation(point, axis, sign, modulus)
                index = image[1]*modulus+image[2]
                assert points[index] == image
                assert rotation(image, axis, -sign, modulus) == point
                neighbors.append(index)
            edges.append(neighbors)
        # Track every input residue of d at once by packing the indicator functions.
        value = [1 << d for _, _, d in points]
        for _ in range(s):
            value = [value[i] ^ value[j] ^ value[k] ^ value[l] for i, j, k, l in edges]
        for (_, _, d), result in zip(points, value):
            expected = (1 << ((d+s) % modulus)) ^ (1 << ((d-s) % modulus))
            assert result == expected
            assert (result >> (2*s)) & 1 == int(d % (2*s) == s)
        total += len(points)
    print("Dyadic input pairs, all d indicators", total)


def odd_control():
    p = 7
    identity = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    group = {identity}
    stack = [identity]
    while stack:
        matrix = stack.pop()
        for axis in (1, 2):
            image = tuple(rotation(column, axis, 1, p) for column in matrix)
            if image not in group:
                stack.append(image)
                group.add(image)
    orbit = {matrix[0] for matrix in group}
    shell = {(e, b, d) for e, b, d in product(range(p), repeat=3)
             if (e*e+8*(b*b+d*d)-1) % p == 0}
    assert orbit == shell and len(group) == 336 and len(shell) == 42
    assert sum(d == 0 for e, b, d in shell) == 8
    point = identity[0]
    for _ in range(4):
        point = rotation(point, 2, 1, p)
    assert point == (p-1, 0, 0)
    print("Group, unit shell, determinant-zero fiber", len(group), len(orbit), 8)
    return sorted(shell)


def vector_bits(values):
    return int.from_bytes(np.packbits(values, bitorder="little").tobytes(), "little")


def reduce_vector(vector, basis):
    combination = 0
    while vector:
        pivot = vector.bit_length()-1
        if pivot not in basis:
            break
        column, terms = basis[pivot]
        vector ^= column
        combination ^= terms
    return vector, combination


def odd_filtration(shell):
    """Certify a finite filtration on the 21 antipodal points at seven."""
    def negative(q):
        return tuple(-x % 7 for x in q)

    points = [q for q in shell if q < negative(q)]
    edges = []
    for axis, sign in product((1, 2), (-1, 1)):
        images = [rotation(q, axis, sign, 7) for q in points]
        edges.append([points.index(min(q, negative(q))) for q in images])

    def actions(value):
        moves = [sum(((value >> j) & 1) << i for i, j in enumerate(edge)) for edge in edges]
        across_b = moves[0] ^ moves[1]
        across_d = moves[2] ^ moves[3]
        return (across_b ^ across_d, -1), (across_b, 0), (across_d, 0), (moves[0], 1), (moves[2], 1)

    start = sum((d == 0) << i for i, (_, _, d) in enumerate(points))
    spaces = {k: {} for k in range(-3, 3)}
    queue = [(start, 0)]
    for value, grade in queue:
        grade = min(grade, 2)
        value, _ = reduce_vector(value, spaces[grade])
        if not value:
            continue
        assert grade >= -2
        spaces[grade][value.bit_length()-1] = value, 0
        queue.append((value, grade+1))
        queue.extend((w, grade+change) for w, change in actions(value))
    assert [len(v) for v in spaces.values()] == [0, 1, 4, 8, 11, 12]

    def quotient(value, grade):
        assert not reduce_vector(value, spaces[grade])[0]
        for i, (column, _) in sorted(spaces[grade-1].items(), reverse=True):
            if (value >> i) & 1:
                value ^= column
        return value

    def symbol(state):
        result = [0]*5
        for index, value in enumerate(state):
            adjacency, _, opposite_d, _, inverse_d = actions(value)
            for image, change in (adjacency, opposite_d, inverse_d):
                if 0 <= index+change < 5:
                    result[index+change] ^= image
        return tuple(quotient(value, i-2) for i, value in enumerate(result))

    states = [(0, 0, quotient(start, 0), 0, 0)]
    for _ in range(6):
        states.append(symbol(states[-1]))
    assert all(any(row) for row in states)
    assert states[2] == states[6] and states[4] != states[0]
    assert all(not (row[3] or row[4]) for row in states[2:])
    print("Odd dimensions", [len(v) for v in spaces.values()])
    print("Leading states", [[hex(w) for w in row] for row in states])


def adjacency_checks(shell):
    for h in range(4):
        s = 1 << h
        width = 4*s if h else 1
        points = [lift(b, d, width) for b, d in product(range(width), repeat=2)]
        edges = []
        for axis, sign in product((1, 2), (-1, 1)):
            odd = [shell.index(rotation(point, axis, sign, 7)) for point in shell]
            low = [rotation(point, axis, sign, width) for point in points]
            dyadic = np.array([b*width+d for _, b, d in low])
            edges.append((len(shell)*dyadic[:, None]+odd).ravel())
        vector = np.array([d7 == 0 and (h == 0 or d == 2*s)
                           for _, _, d in points for _, _, d7 in shell], dtype=np.uint8)
        target = vector_bits([d7 == 0 and (h == 0 or d % (2*s) == s)
                              for _, _, d in points for _, _, d7 in shell])
        basis = {}
        relation = None
        for j in range(257):
            bits = vector_bits(vector)
            if j == s:
                print("Mixed depth, states, power discrepancies", h, len(vector),
                      (bits ^ target).bit_count())
            reduced, terms = reduce_vector(bits, basis)
            if not reduced and relation is None:
                relation = terms ^ (1 << j)
            if relation is not None and j >= s:
                break
            if reduced:
                basis[reduced.bit_length()-1] = reduced, terms ^ (1 << j)
            i0, i1, i2, i3 = edges
            vector = vector[i0] ^ vector[i1] ^ vector[i2] ^ vector[i3]
        residual, solution = reduce_vector(target, basis)
        assert relation == 1 << (4*s+1 if h else 3)
        assert bool(residual) == bool(h)
        print("Krylov dimension, relation, solution", len(basis), hex(relation) if relation else None,
              hex(solution) if not residual else None)


def determinants(target, h, odd):
    """Enumerate unsigned horizontal rows, keeping the positive orientation."""
    level = odd << (h+1)
    pairs = norm_pairs(target)
    result = Counter()
    for b in range(5, target//2+1, 8):
        for x, y in pairs[target-2*b]:
            for u, v in pairs[b]:
                determinant = 2*(y*u-x*v)
                if determinant > 0 and determinant % (2*level) == level:
                    result[determinant] += 1
    return result


def odd_counterexample():
    small = determinants(31, 1, 7)
    middle = determinants(31*9, 2, 7)
    large = determinants(31*81, 2, 7)
    assert not small and not middle
    assert large == Counter({56: 1, 168: 2, 728: 2, 840: 2})
    print("Odd counterexample at 31, 279, 2511", small, middle, large)


if __name__ == "__main__":
    start = process_time()
    dyadic_checks()
    shell = odd_control()
    odd_filtration(shell)
    adjacency_checks(shell)
    odd_counterexample()
    print("Rotation CPU", process_time()-start)

