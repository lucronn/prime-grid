"""Check the size of binary-section and pure-power state spaces."""

import resource
from math import comb, gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_inspector_mersenne_total import progression, split_pairs


def section_rank(values, depth):
    width = len(values) >> depth
    pivots = {}
    for level in range(depth + 1):
        step = 1 << level
        for offset in range(step):
            # One bit per byte in the packed binary row.
            row = int.from_bytes(values[offset : width * step : step], "little")
            while row:
                key = row.bit_length()
                if key not in pivots:
                    pivots[key] = row
                    break
                row ^= pivots[key]
        assert len(pivots) == (1 << (level + 1)) - 1
    return len(pivots), width


def odd_composites(limit):
    count = 0
    for p in range(9, limit + 1, 2):
        b = next((r for r in range(3, isqrt(p) + 1, 2) if p % r == 0), None)
        if b is None:
            continue
        a = p // b
        x = 1 << a
        repunit = ((1 << p) - 1) // (x - 1)
        assert gcd(x - 1, repunit) == 1 and isqrt(repunit) ** 2 != repunit
        if b >= 5:
            h = (b - 1) // 2
            partial = sum(comb(2 * i, i) << ((a - 2) * i) for i in range(h + 1))
            height = x**h
            assert (partial**2 - repunit) % height == 0
            assert height < (x - 1) * partial
            assert 2 * (height + (x - 1) * partial) < (x - 1) * height
        count += 1
    return count


def check_cycles():
    # A repeat by the time of the first of two known Mersenne primes
    # would keep both positive outputs recurring through the upper bound.
    first = 82_589_933
    second = 136_279_841
    last = 464_061_209
    max_period = (first - 3) // 2
    # Four successive repeats at the first anchor force 3 and 5 to divide
    # the period. Write the step in the odd exponent as 30*d.
    assert first + 8 * max_period <= last
    assert second + 6 * max_period <= last
    count = max_period // 15 + 1
    alive = bytearray([1]) * count
    alive[0] = 0
    probes = [(first, 4), (second, 3)]
    for q in range(7, 252, 2):
        if any(q % i == 0 for i in range(3, isqrt(q) + 1, 2)):
            continue
        residues = {
            (-p * pow(30 * k, -1, q)) % q
            for p, terms in probes
            for k in range(1, terms + 1)
        }
        for r in residues:
            alive[r::q] = bytes((count - 1 - r) // q + 1)
    assert sum(alive) == 1741
    max_checked = 0
    for d, needed in enumerate(alive):
        if not needed:
            continue
        found = False
        for p, _ in probes:
            for k in range(1, 1 + (last - p) // (30 * d)):
                max_checked = max(max_checked, k)
                if not fmpz(p + 30 * k * d).is_prime():
                    found = True
                    break
            if found:
                break
        assert found
    print(
        "Periods, survivors after small primes, maximum repeat",
        max_period,
        sum(alive),
        max_checked,
    )


def main():
    start = process_time()
    print("Composite exponents checked", odd_composites(2047))
    largest = 2**20 - 1
    print("Total product rank and width", section_rank(progression(largest, 24), 9))
    print("Third level rank and width", section_rank(split_pairs(largest, 3), 9))
    check_cycles()
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    ctx.threads = 1
    main()
