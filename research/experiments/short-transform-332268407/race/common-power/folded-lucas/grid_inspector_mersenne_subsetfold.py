"""Exact-cardinality cancellation and an aggregate parity of two prefix counts."""

import resource
from functools import cache
from math import comb, isqrt
from time import process_time

from flint import fmpz


def size_rows(m):
    """Independent direct cyclic product, retaining every subset size separately."""
    mask = (1 << m) - 1
    row = [1] + [0] * m
    for j in range(m):
        for size in range(j + 1, 0, -1):
            old = row[size - 1]
            row[size] ^= ((old << j) & mask) | (old >> (m - j))
    return row


def direct_checks():
    # The only composite panels use the known small controls 511 and 2047.
    for p, orders in ((3, ()), (5, ()), (7, ()), (9, (7, 73)), (11, (23, 89))):
        m = 2**p - 1
        full = (1 << m) - 1
        rows = size_rows(m)
        assert rows[0] == rows[m] == 1
        predicted = set()
        for d in orders:
            quotient = m // d
            assert m == d * quotient
            exceptional = [k for k in range(d, m, d) if (k // d) & ~quotient == 0]
            predicted.update(exceptional)
            for length in range(1, p + 1):
                width = 2**length
                tail = max(0, length - (d.bit_length() - 1))
                cap = 2 ** (tail - tail // d.bit_length())
                for first in exceptional:
                    assert sum(first <= k < first + width for k in exceptional) <= cap
        actual = {k for k in range(1, m) if rows[k] != full}
        assert actual == predicted
        width = 2 ** ((p - 1) // 2)
        binomial = [comb(m, k) for k in range(m + 1)]
        upper = sum(max(binomial[i : i + width]) for i in range(0, m + 1, width))
        assert width * upper <= 3 * 2**m
        selected = [k for k in actual if k % 12 == 2]
        value = 0
        for k in range(2, m, 12):
            value ^= rows[k]
        assert bool((value >> 1) & 1) == bool(fmpz(m).is_prime())
        print(
            "p, nonconstant rows, selected, final support",
            p,
            len(actual),
            len(selected),
            value.bit_count(),
        )


def pairs(bound):
    """Count (u, v) with u = 1 mod 4 and uv at most bound."""
    width = isqrt(bound)
    total = sum(bound // u for u in range(1, width + 1, 4))
    total += sum((bound // v + 3) // 4 for v in range(1, width + 1))
    return total - width * ((width + 3) // 4)


def aggregate(m):
    @cache
    def prefix(bound):
        parity = pairs(bound) & 1
        for a in range(3, isqrt(bound) + 1, 2):
            parity ^= prefix(bound // (a * a))
        return parity

    result = prefix(m) ^ prefix(m - 1)
    states = prefix.cache_info().currsize
    prefix.cache_clear()
    return result, states


def prefix_checks():
    # Compare small summatory counts with a literal rectangle and square sieve.
    limit = 2048
    squarefree = [True] * (limit + 1)
    for a in range(2, isqrt(limit) + 1):
        for index in range(a * a, limit + 1, a * a):
            squarefree[index] = False
    all_counts = [0] * (limit + 1)
    masked = [0] * (limit + 1)
    for u in range(1, limit + 1, 4):
        for j in range(u, limit + 1, u):
            all_counts[j] += 1
            masked[j] += squarefree[u]
    running = 0
    for index in range(1, limit + 1):
        running += all_counts[index]
        assert running == pairs(index)
        assert masked[index] % 2 == aggregate(index)[0]
    print("Small prefix and difference checks", limit)
    for p in range(3, 36, 2):
        m = 2**p - 1
        started = process_time()
        bit, states = aggregate(m)
        elapsed = process_time() - started
        assert bit == int(fmpz(m).is_prime())
        if p >= 21:
            print("p, bit, states, CPU ms", p, bit, states, round(1000 * elapsed, 3))


def density_checks():
    # Check the run bound for every odd denominator in a short control range.
    for d in range(3, 8192, 2):
        b = d.bit_length() - 1
        for p in (13, 31, 63, 127):
            quotient = (1 << p) // d
            zeros = p - quotient.bit_count()
            assert zeros >= b + (p - b) // (b + 1)
    low, high = 332_192_831, 450_000_000
    assert 2 * low + 1 > 2**29
    q = 2**76
    assert (q * (q + 1) ** 2).bit_length() < low
    # log(2) > 2/3 bounds the base-two cost of the Euler product.
    for scale, bits, root, charge in ((2, 29, 14, 1422), (3, 76, 19, 17)):
        assert 3 * high < 2 * charge * bits * (2**root - 1)
        saving = isqrt(scale * (low + 1)) - 3 - charge
        print("Assumed minimum bits, density saving in bits", bits, saving)
    half = (low - 1) // 2
    local = isqrt(3 * (half + 1)) - 3 - 17
    # The binomial distribution costs a factor of three in the local bound.
    long_gap = half - (high // 76) - local
    assert long_gap >= 2
    print("Random subset density saving in bits", local - 2)
    print("Full-width loop length exceeds", "2^" + str(half))


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    started = process_time()
    direct_checks()
    prefix_checks()
    density_checks()
    print("CPU seconds", process_time() - started)


if __name__ == "__main__":
    main()
