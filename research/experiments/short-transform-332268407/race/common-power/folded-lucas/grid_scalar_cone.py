"""Single-output ranks for the cubic tower after three Cartier steps."""

from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, nmod_poly


K0 = 191_897


def verify_sizes():
    """Use only small integers to enclose both large powers of three."""
    m, d, cut = 332_192_807, 209_590_335, 52_397_500
    assert 3**31_867 > 2**50_508
    assert 3**15_601 < 2**24_727
    assert 50_508 * d > (m + 14) * 31_867
    assert K0 < 2**18 and d % 2 and m % 2 and K0 % 3 == 2
    assert 20 + 16 * cut < 2**30
    assert 30 * 15_601 + 4 * (cut + 1) * 24_727 < m * 15_601
    print("Rank at cut", cut, "strictly above 2 to the power", 50_508 * cut // 31_867)


def theta(length):
    w = nmod_poly([], 2)
    for a in range(1, isqrt(length - 1) + 1):
        if a % 3:
            w[a * a] = 1
    return w


def initial(target, limit):
    """H = W² times the eighth root of (W + W⁴)/q, through q^limit."""
    n = limit + 1
    w = theta(n + 1)
    root = nmod_poly([], 2)
    for a in range(1, isqrt(8 * limit + 1) + 1, 2):
        if a % 3:
            root[(a * a - 1) // 8] = 1
    value = root.mul_low(w.pow_trunc(2, n), n)
    # The theta quotient is 1 on the short windows used in the rank proof.
    exponent = -target % (1 << n.bit_length())
    if exponent:
        value = value.mul_low(w.right_shift(1).pow_trunc(exponent, n), n)
    return value


def section(poly, digit):
    return nmod_poly([int(x) for x in poly.coeffs()[digit::3]], 2)


def projected_rows(target, limit, cut):
    """Multiply each trit monomial and project out one base-three digit at a time."""
    assert target % 3 == 2 and 2 <= limit <= target
    values = [section(initial(target, limit), 2)]
    digits = target // 3
    length = (limit - 2) // 3 + 1
    for site in range(1, cut + 1):
        digits, digit = divmod(digits, 3)
        w = theta(length)
        next_values = []
        for value in values:
            for power in range(3):
                next_values.append(section(value, digit))
                if power < 2:
                    value = value.mul_low(w, length)
        values = next_values
        length = (length + 2 - digit) // 3
        yield site, length, values


def reverse_axis(continuations, shape, axis, delta):
    """Apply the transpose of one local Cartier transition."""
    last = axis == len(shape) - 1
    result = [np.zeros_like(continuations[0]) for _ in range(2)]
    for carry, terms in enumerate(((0,), (1, 2, 3))):
        for exponent in range(shape[axis]):
            dest = (slice(None),) * axis + (exponent,)
            for term in terms:
                power = exponent + term
                outgoing = power % 2
                if last:
                    if outgoing == delta:
                        continue
                    new_exponent = power // 2
                    outgoing = 0
                else:
                    new_exponent = (power + 2 - 3 * outgoing) // 2
                source = (slice(None),) * axis + (new_exponent,)
                result[carry][dest] ^= continuations[outgoing][source]
    return result


def backward(depth, target):
    """Evaluate all perturbations by pulling the residue through the native tower."""
    r = 3**depth
    a = pow(2, -3, r)
    front = 3 - target
    controls = []
    for _ in range((target + r).bit_length()):
        controls.append((front % 2, a % 2))
        a = (a + r * (a % 2)) // 2
        front = (front - 1) // 2 if front % 2 else front // 2 + 1

    # Enough steps have passed for every monomial to have order at least -1.
    order = front - a
    shape = (5,) * (depth - 1) + (3,)
    for axis, size in enumerate(shape):
        order = np.add.outer(order, 3**(axis + 1) * np.arange(size))
    state = order == -1
    for front_bit, delta in reversed(controls):
        continuations = [state]
        for axis in reversed(range(depth)):
            continuations = reverse_axis(continuations, shape, axis, delta)
        state = continuations[front_bit]

    # Insert x_i² on odd sites and x_i + x_i² on even ones, before the trit shift.
    assert depth % 2
    for axis in range(depth - 1):
        shifted = np.take(state, [2, 3, 4], axis=axis)
        if axis % 2:
            shifted ^= np.take(state, [1, 2, 3], axis=axis)
        state = shifted
    return state.flatten().astype(int).tolist()


def rank(polys):
    pivots = {}
    for poly in polys:
        bits = "".join(str(int(v)) for v in reversed(poly.coeffs()))
        value = int(bits or "0", 2)
        while value:
            i = value.bit_length()
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def checks():
    for depth, m, k in ((3, 5, 11), (5, 7, 17), (7, 11, 11)):
        target = k << (m - 3)
        assert target < 3**(depth + 1)
        *_, (_, length, polys) = projected_rows(target, target, depth)
        exact = backward(depth, target)
        assert length == 1 and [int(p[0]) for p in polys] == exact
        print("Depth, perturbations, ones", depth, len(exact), sum(exact))

    m, depth = 21, 23
    limit = 1 << (m - 3)
    target = K0 * limit
    assert target < 3**depth
    for site, length, polys in projected_rows(target, limit, 6):
        dimension = rank(polys)
        assert dimension == min(length, 3**site)
        print("Cut, rows, columns, rank", site, len(polys), length, dimension)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    verify_sizes()
    checks()
    print("CPU seconds", round(process_time() - start, 3))
