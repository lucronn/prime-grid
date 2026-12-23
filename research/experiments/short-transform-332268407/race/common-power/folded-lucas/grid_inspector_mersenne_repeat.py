"""Repeat the base-four section and verify finite linear-state bounds."""

import resource
from gzip import decompress
from math import isqrt, lcm
from time import process_time

from flint import ctx, fmpz

from grid_inspector_mersenne_packet import position, primitive_table
from grid_inspector_mersenne_primelevel import lucas_lehmer
from grid_knownresidual import exponents
from grid_select_conditional import LIST


def linear_degree(stream):
    """Shortest autonomous binary recurrence fitting the finite word."""
    feedback = backup = 1
    degree = history = 0
    previous = -1
    for i, bit in enumerate(stream):
        history = (history << 1) | bit
        if (feedback & history).bit_count() % 2:
            old = feedback
            feedback ^= backup << (i - previous)
            if 2 * degree <= i:
                degree = i + 1 - degree
                backup, previous = old, i
    return degree


def prefix(stream):
    result = [0]
    for bit in stream:
        result.append(result[-1] ^ bit)
    return result


def check_rows():
    levels = 8
    width = 32
    limit = (width - 1) * 4 ** (levels - 1) + (4 ** (levels - 1) - 1) // 3
    primitive, raw = primitive_table(limit)
    maximum = 96 * limit + 31
    higher = set()
    for q in range(3, isqrt(maximum) + 1, 2):
        if fmpz(q).is_prime():
            value = q**3
            while value <= maximum:
                higher.add(value)
                value *= q * q
    for values in (primitive, raw):
        current = values
        combinations = {0}
        for k in range(levels):
            step = 4**k
            row = current[:width]
            offset = (step - 1) // 3
            assert row == values[offset : offset + width * step : step]
            if values is primitive:
                for n, bit in enumerate(row):
                    norm = ((3 * n + 1) << (2 * k + 5)) - 1
                    assert norm == 96 * (step * n + offset) + 31
                    assert bit == (fmpz(norm).is_prime() or norm in higher)
            encoded = int.from_bytes(row, "little")
            combinations |= {item ^ encoded for item in combinations}
            assert len(combinations) == 1 << (k + 1)
            current = current[1::4]
        print(
            "Levels, residual columns, distinct XORs", levels, width, len(combinations)
        )

    odd = list(range(5, 26, 2))
    expected = [int(fmpz(p).is_prime() and lucas_lehmer(p)) for p in odd]
    for values in (primitive, raw):
        steps = []
        while len(values):
            steps.append(values[0])
            values = values[1::4]
        assert steps == expected
    assert position(25) <= limit < position(27)
    for mask in range(1 << len(odd)):
        running = prefix(bit & (mask >> i) for i, bit in enumerate(steps))
        for j in range(len(odd) + 1):
            assert running[j] == sum(expected[i] for i in range(j) if mask >> i & 1) % 2
    print("Special indices, hits, masks", len(steps), sum(steps), 1 << len(steps))


def check_verified_prefix():
    known = exponents()
    source = decompress(LIST.read_bytes()).decode()
    last = 82_589_933
    assert known[50] == last
    assert 'name="M51"></a>51</td>' in source
    assert 'name="M52"></a>52<span title="Provisional ranking' in source
    anchor = max(p for p in known[:51] if p % 4 == 3)
    gap = (last - anchor) // 4
    assert anchor == 37_156_667
    assert (anchor - 5) // 2 >= gap
    print(
        "Last verified 3 mod 4 hit, zero run, linear dimension bound",
        anchor,
        gap,
        gap + 1,
    )

    hits = set(known)
    for size in (512, 4096, 32768):
        word = [int(2 * j + 5 in hits) for j in range(size)]
        print(
            "Sample, hits, degree, prefix degree",
            size,
            sum(word),
            linear_degree(word),
            linear_degree(prefix(word)),
        )


def prime_stride_bound(first, last, r_max, orbit_primes):
    assert first % 2 == last % 2 == 1
    primes = {
        r
        for r in range(3, r_max + 1, 2)
        if all(r % d for d in range(3, isqrt(r) + 1, 2))
    }
    assert set(orbit_primes) <= primes
    orders = [next(j for j in range(1, r) if pow(2, j, r) == 1) for r in orbit_primes]
    orbit = lcm(*orders)
    fibers = 2 ** (len(primes) - len(orbit_primes))
    size = (last - first) // 2 + 1
    skip = max(0, (r_max - first) // 2 + 1)
    d = (size - skip) // r_max
    assert first + 2 * skip > r_max and orbit * fibers > d
    print(
        "Slots, skipped, maximum excluded degree, orbit, fiber",
        size,
        skip,
        d,
        orbit,
        fibers,
    )
    return d


def check_bounds():
    orbit_primes = [17, 19, 23, 29, 31]
    d = prime_stride_bound(5, 449_999_947, 43, orbit_primes)
    assert 5 + 2 * d < 136_279_841
    d = prime_stride_bound(332_237_683, 449_999_947, 37, orbit_primes)
    print("Prize interval stable from", 332_237_683 + 2 * d)
    # An example attaining the orbit-times-fiber bound at strides 3, 5, 7.
    toy = [
        int(p % 3 != 0 and p % 5 != 0 and p % 7 in (1, 2, 3, 5))
        for p in range(11, 431, 2)
    ]
    assert toy[:105] == toy[105:]
    d = prime_stride_bound(11, 331, 7, [5, 7])
    assert d == 23
    assert any(toy[d:161]) and linear_degree(toy[:161]) == d + 1
    assert linear_degree(toy) == d + 1
    print("Two periods, toy degree", len(toy), linear_degree(toy))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (2, 3))
    ctx.threads = 1
    start = process_time()
    check_rows()
    check_verified_prefix()
    check_bounds()
    print("CPU seconds", process_time() - start)
