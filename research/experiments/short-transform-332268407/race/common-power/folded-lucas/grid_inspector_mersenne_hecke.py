"""Check class multiplicity collisions against level-one Hecke traces."""

import resource
from math import factorial, gcd, isqrt
from time import process_time


def bounds():
    # All exponents here are binary logarithms or ordinary small integers.
    floor_p = 332_192_831
    width_bits = 2**20 + 16 * 65_536
    position_bits = 163_999_260
    order_bits = 81_999_615
    assert 2 * (width_bits + position_bits) < floor_p - 2
    # For N=2^position_bits and d=2^order_bits, N > 2*d^2*log2(N).
    assert 2 * position_bits < 2 ** (position_bits - 2 * order_bits)
    for residue, prime, root in [(1, 5, 2), (5, 5, 2), (7, 13, 4), (11, 7, 2)]:
        assert pow(2, 12, prime) == 1
        assert (1 - pow(2, residue, prime) - root**2) % prime == 0
    print("bits for W, positions, moment order", width_bits, position_bits, order_bits)


def forms(n):
    """Return 6 H(n) and the unweighted number of primitive reduced forms."""
    hurwitz = primitive = 0
    for a in range(1, isqrt(n // 3) + 1):
        for b in range(n % 2, a + 1, 2):
            if (n + b * b) % (4 * a):
                continue
            c = (n + b * b) // (4 * a)
            if c < a:
                continue
            signs = 1 if b == 0 or b == a or a == c else 2
            if gcd(a, b, c) == 1:
                primitive += signs
            if a == b == c:
                hurwitz += 2
            elif a == c and b == 0:
                hurwitz += 3
            else:
                hurwitz += 6 * signs
    return hurwitz, primitive


def collision(length, order):
    """Find two distinct subsets with identical low power sums."""
    table = {}
    for mask in range(1 << length):
        key = tuple(
            sum(i**j for i in range(length) if mask >> i & 1) for j in range(order)
        )
        if key in table:
            old = table[key]
            offset = ((mask ^ old) & -(mask ^ old)).bit_length() - 1
            diff = [((mask >> i) & 1) - ((old >> i) & 1) for i in range(offset, length)]
            return [a * diff[0] for a in diff]
        table[key] = mask
    raise AssertionError("no equal sums in this window")


def trace(q, counts, weight):
    # n=q is nonsquare. counts[t] is 6 H(4q-t^2) for nonnegative t.
    elliptic = 0
    for t, count in enumerate(counts):
        prev, cur = 0, 1
        for _ in range(weight - 2):
            prev, cur = cur, t * cur - q * prev
        elliptic += (2 if t else 1) * count * cur
    assert elliptic % 12 == 0
    hyperbolic = sum((1 << j) ** (weight - 1) for j in range(q.bit_length() // 2))
    return -(elliptic // 12) - hyperbolic


def eigenvalue(degree, weight):
    # The one-dimensional spaces have normalized eigenform Delta E_(weight-12).
    second = {12: -24, 16: 216, 18: -528, 20: 456, 22: -288, 26: -48}
    if weight not in second:
        assert weight in (4, 6, 8, 10, 14)
        return 0
    prev, cur = 0, 1
    for _ in range(degree):
        prev, cur = cur, second[weight] * cur - (1 << (weight - 1)) * prev
    return cur


def check(p, width, length, order):
    degree = p - 2
    q = 1 << degree
    values = [forms(4 * q - t * t) for t in range(isqrt(4 * q) + 1)]
    original = [count for count, _ in values]
    changed = original.copy()
    diff = collision(length, order)
    assert diff[0] == 1
    assert all(sum(a * i**j for i, a in enumerate(diff)) == 0 for j in range(order))
    for i, a in enumerate(diff):
        t = 1 + width * i
        assert t * t < 2 * q
        _, primitive = values[t]
        assert primitive % degree == 0 and primitive >= 2 * degree
        assert primitive + degree * a > 0
        changed[t] += 6 * degree * a
    assert original[1] % 6 == changed[1] % 6 == 0
    bits = (original[1] // 6 % 2, changed[1] // 6 % 2)
    assert bits == (int(p in (13, 17)), int(p == 11))
    modulus = degree * width**order * factorial(order)
    for weight in (4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 26):
        assert trace(q, original, weight) == eigenvalue(degree, weight)
    first_change = None
    for weight in range(4, 82, 2):
        delta = trace(q, changed, weight) - trace(q, original, weight)
        assert delta % modulus == 0
        if weight - 2 < order:
            assert delta == 0
        if delta and first_change is None:
            first_change = weight
    print(
        "p, parity pair, modulus, first changed weight, collision",
        p,
        bits,
        modulus,
        first_change,
        diff,
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (3, 4))
    start = process_time()
    bounds()
    check(11, 28, 2, 1)
    check(13, 20, 4, 2)
    check(17, 20, 12, 4)
    print("CPU seconds", process_time() - start)
