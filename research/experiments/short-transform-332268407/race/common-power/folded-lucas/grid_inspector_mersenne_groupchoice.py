"""One cubic round or two quadratic rounds for a 21-bit group search."""

import resource
from math import comb, exp, log

from flint import fmpz

from grid_inspector_mersenne_packet import position, primitive_table


def prefix(bits, n):
    """Multiply by 1+s+...+s^(n-1) over F2, truncated to n bits."""
    mask = (1 << n) - 1
    step = 1
    while step < n:
        bits ^= (bits << step) & mask
        step *= 2
    return bits


def quadratic(bits, n):
    return bits & prefix(bits, n)


def cubic(bits, n):
    pairs = bits ^ quadratic(bits, n)
    return bits ^ (bits & prefix(pairs, n))


def index_xor(bits, n):
    """Fold a power-of-two block to the XOR of all its occupied indices."""
    result = 0
    while n > 1:
        n //= 2
        upper = bits >> n
        if upper.bit_count() % 2:
            result |= n
        bits = (bits & ((1 << n) - 1)) ^ upper
    return result


def two_round(bits, n):
    half = n // 2
    a = quadratic(bits >> half, half)
    if a.bit_count() % 2:
        return half + index_xor(a, half)
    return index_xor(quadratic(bits & ((1 << half) - 1), half), half)


def exhaustive():
    size = 16
    for bits in range(1 << size):
        occupied = [i for i in range(size) if bits >> i & 1]
        low = [i for i in occupied if i < size // 2]
        high = [i for i in occupied if i >= size // 2]
        block = high if len(high) % 4 in (1, 2) else low
        answer = 0
        for i in block[::2]:
            answer ^= i
        if block and block[0] >= size // 2:
            answer |= size // 2
        assert two_round(bits, size) == answer
        expected = 0
        for rank, i in enumerate(occupied):
            if (1 + rank + comb(rank, 2)) % 2:
                expected |= 1 << i
        assert cubic(bits, size) == expected
        if 1 <= len(occupied) <= 3:
            assert index_xor(expected, size) == occupied[0]
    print("Selector masks", 1 << size)


def series_check():
    labels = (5, 7, 11, 13, 17, 19, 23)
    table, _ = primitive_table(position(max(labels)))
    hit_bits = sum(int(table[position(p)]) << i for i, p in enumerate(labels))
    expected = sum(
        int(fmpz((1 << p) - 1).is_prime()) << i for i, p in enumerate(labels)
    )
    assert hit_bits == expected
    for mask in range(1 << len(labels)):
        bits = mask & hit_bits
        answer = two_round(bits, 8)
        if 1 <= bits.bit_count() <= 2:
            assert bits >> answer & 1
        if 1 <= bits.bit_count() <= 3:
            assert bits >> index_xor(cubic(bits, 8), 8) & 1
    print("Primitive-series masks", 1 << len(labels))


def full_width_check():
    n = 1 << 21
    for indices in ((0,), (n - 1,), (7, n - 1), (3, n // 2, n - 2), (1, 11, 15)):
        bits = sum(1 << i for i in indices)
        assert index_xor(cubic(bits, n), n) == indices[0]
        if len(indices) <= 2:
            assert two_round(bits, n) in indices
    print("Packed synthetic labels", n)


def bounds():
    # Rounded outward from the archived packet and uniform-screen calculations.
    outputs = 1 << 21
    needed = 2032620
    candidates = 2329787
    coverage = 0.509510023971
    lower = 2.9867e-7
    h = -log(1 - coverage)
    assert 0.71235 < h < 0.712351
    assert h - log(2) + (needed - 1 - outputs // 2) * lower > 0.313
    total = 0.71235
    one_round = exp(-total) * (total + total**2 / 2 + total**3 / 6)

    def guarantee(a):
        b = total - a
        return exp(-a) * (a + a * a / 2) + exp(-total) * (1 + a**3 / 6) * (
            b + b * b / 2
        )

    adaptive = min(guarantee(0.313), guarantee(0.357))
    n = 3 * needed - outputs - 1 - candidates
    assert n * lower < 1
    charge = (comb(n, 3) - comb(n, 2) / 3) * lower**3
    upper = 1 - (1 - 0.509511) * (1 + charge)
    assert upper < 0.5 < adaptive < one_round
    print("Cubic, adaptive quadratic lower bounds", one_round, adaptive)
    print(
        "Unique labels, charge, high-coverage quadratic upper bound", n, charge, upper
    )


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (2, 3))
    bounds()
    series_check()
    exhaustive()
    full_width_check()


if __name__ == "__main__":
    main()
