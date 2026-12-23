"""Check the binary rank of one column under individual tree returns."""
from itertools import product
from time import process_time

from flint import ctx
import numpy as np

from grid_thirteen_bands import K, orbit
from grid_twist_thirteen import A, B, S


def generators():
    """Verify the rotations at 3 and the three independent lifts at 9."""
    direct = B @ S * pow(2, -1, 9) % 9
    left = -B @ A * pow(4, -1, 9) % 9
    # Map (a,b,c) to ((sqrt(13)x+y)/8,(sqrt(13)x-y)/8,z/4) mod 3.
    change = np.array([[1, 0, 2], [0, 0, 1], [1, 2, 0]])
    quarter = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
    cycle = np.array([[0, 0, -1], [1, 0, 0], [0, -1, 0]])
    assert np.array_equal(change @ direct % 3, quarter @ change % 3)
    assert np.array_equal(change @ left % 3, cycle @ change % 3)
    mixed = left @ left @ direct % 9
    words = [left @ left @ left, direct @ direct @ direct @ direct, mixed @ mixed]
    identity = np.eye(3, dtype=int)
    assert all(np.array_equal(word % 3, identity) for word in words)
    lifts = np.array([(word % 9 - identity) // 3 for word in words])
    assert lifts.tolist() == [
        [[1, 0, 1], [0, 0, 0], [2, 2, 2]],
        [[1, 2, 0], [2, 2, 2], [0, 0, 0]],
        [[0, 0, 0], [1, 0, 1], [2, 1, 0]],
    ]
    combos = np.array(list(product(range(3), repeat=3)))
    assert len(np.unique(combos @ lifts.reshape(3, 9) % 3, axis=0)) == 27


def binary_rank(column, inverse):
    """Close a mask under pullback, expanding only linearly independent rows."""
    basis = {}
    pending = [column]
    while pending:
        mask = pending.pop()
        row = int.from_bytes(np.packbits(mask), "little")
        while row and row.bit_length() in basis:
            row ^= basis[row.bit_length()]
        if row:
            basis[row.bit_length()] = row
            pending.extend(mask[move] for move in inverse[:2])
    return len(basis)


def predicted_rank(r, square):
    d = 1
    while d < r and (square - 1) % 3**(d + 1) == 0:
        d += 1
    return (2 * 3**(2*r - 1) + 5 - 3**(2*d - 1)) // 4


def columns():
    for r in range(1, 5):
        modulus = 3**r
        squares, inverse, _ = orbit(modulus)
        target = (32 - pow(4, -K, modulus)) * pow(16, -1, modulus) % modulus
        assert (target - 1) % min(9, modulus) == 0
        if r >= 3:
            assert target % 27 == 10
        cases = set(range(1, modulus, 3)) if r <= 3 else {1, 4, 28, target}
        for square in sorted(cases):
            mask = (13*squares - 16*square) % modulus == 0
            rank = binary_rank(mask, inverse)
            assert rank == predicted_rank(r, square)
            if square == target:
                print("Modulus, states, target rank, columns checked",
                      modulus, len(squares), rank, len(cases))


def angles(r):
    """Check the odd-level angular shifts by solving the circle equation."""
    modulus = 3**r
    height = 3**(r//2)
    last = height**2
    target = (32 - pow(4, -K, modulus)) * pow(16, -1, modulus) % modulus
    beta, = [x for x in range(1, modulus, 3) if x*x % modulus == target]
    # Powers of (-4+3i)/5 enumerate rotations equal to the identity mod 3.
    circle = []
    u, v = 1, 0
    for _ in range(modulus//3):
        circle.append((u, v))
        u, v = ((-4*u - 3*v)*pow(5, -1, modulus) % modulus,
                (3*u - 4*v)*pow(5, -1, modulus) % modulus)
    assert len(set(circle)) == modulus//3 and (u, v) == (1, 0)
    base, = [i for i, (u, v) in enumerate(circle) if (u+v) % modulus == beta]
    delta = circle.index((1, last))
    for sign, k, d in product((1, -1), range(3), range(3)):
        radius = 1 - last*k*k*pow(2, -1, modulus)
        normal = 1 - last*d*d*pow(4, -1, modulus)
        first = []
        second = []
        for i, (u, v) in enumerate(circle):
            if (radius*normal*(u+sign*v) + last*k*d - beta) % modulus == 0:
                first.append(i)
            if (radius*normal*(u-sign*v) + sign*last*k*d - beta) % modulus == 0:
                second.append(i)
        shift = -k*k + d*d
        assert first == [sign*(base + delta*(shift-k*d)) % len(circle)]
        assert second == [(-sign*base + delta*(-sign*shift+k*d)) % len(circle)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    generators()
    columns()
    for r in (3, 5, 7):
        angles(r)
    print("Angular shifts checked modulo 27, 243 and 2187")
    print("CPU seconds", round(process_time()-start, 3))
