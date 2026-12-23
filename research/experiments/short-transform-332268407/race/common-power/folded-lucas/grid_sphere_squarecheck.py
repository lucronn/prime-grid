"""Independent positive-pair, Euler and integer-box checks on small lines."""

from collections import Counter
from math import gcd, isqrt
from statistics import median
from time import process_time

from flint import fmpz

from grid_sphere_square import decision
from grid_sphere_squarelift import replay, table


def direct(n):
    """Independent positive-pair count without a modular filter."""
    total = 0
    for z in range(1, isqrt(n // 2) + 1, 2):
        square = n - 2 * z * z
        total += isqrt(square) ** 2 == square
    return total


def euler(n):
    """Pentagonal pairs for E(q)E(q^8), as integer square tests at 3N."""
    parity = 0
    for t in range(1, isqrt(3 * n // 8) + 1, 2):
        if t % 3:
            rem = 3 * n - 8 * t * t
            root = isqrt(rem)
            parity ^= root * root == rem and gcd(root, 6) == 1
    return parity


def compare():
    labels = extra = switches = 0
    for inputs, counts, answers, starts, slope in replay():
        for numbers, row, y in zip(inputs, counts, starts, strict=True):
            prefix = 0
            for i, (n, value) in enumerate(zip(numbers, row, strict=True)):
                assert direct(n) == value
                bit = euler(n)
                assert bit == value % 2
                extra += bit and not fmpz(n).is_prime()
                prefix ^= bit
                assert answers[y + i * slope] == prefix
                labels += 1
                switches += bit
    print(
        "Integer counts, Euler prefixes, marks, composite marks",
        labels,
        labels,
        switches,
        extra,
    )


def box():
    """Compare the same draws at several lift depths with direct residue histograms."""
    q = 3**6
    m = 27 * 7
    step = 8 * m**2
    origins = (8, 11, 9)
    slope = 16
    widths = (16, 8, 4)
    tests = 0
    for e in range(7**2):
        b = 4 * q - 1 + 8 * q * e
        if b % 7 != 2:
            continue
        targets = [
            b + step * (y + i * slope)
            for y, t in zip(origins, widths)
            for i in range(t)
        ]
        reference = None
        for extra in range(3):
            counts, cells, visits, checks = table(
                b, 3, (7,), extra, origins, slope, widths
            )
            if reference is None:
                reference = counts
            assert counts == reference
            u = 3**extra * m
            period = 8 * u**2
            side = isqrt(max(targets)) // (2 * u) + 2
            x_values = Counter(x * x % period for x in range(1, 2 * side * u, 2))
            z_values = Counter(2 * z * z % period for z in range(1, 2 * side * u, 2))
            totals = {}
            for n in {t % period for t in targets}:
                totals[n] = sum(
                    v * z_values[(n - k) % period] for k, v in x_values.items()
                )
            assert checks == sum(totals[n % period] for n in targets)
            assert cells == 2 * (u // 3 // 7) * 8
            if b == 201203:
                print(
                    "Same draw, extra, roots, nodes, exact comparisons",
                    extra,
                    cells,
                    visits,
                    checks,
                )
            tests += 1
    print("Complete congruence counts", tests)


def timing():
    """Measure each lift on the same 28 numbers, including its basis construction."""
    starts = (8, 11, 9)
    widths = (16, 8, 4)
    inputs = [
        201203 + 8 * 189**2 * (y + 16 * i)
        for y, t in zip(starts, widths, strict=True)
        for i in range(t)
    ]
    direct = []
    for _ in range(7):
        begin = process_time()
        for _ in range(1000):
            primes = [fmpz(n).is_prime() for n in inputs]
        direct.append((process_time() - begin) / 1000)
    assert sum(primes) == 8
    print("Direct median CPU", median(direct))
    reference = None
    for extra in range(4):
        times = []
        for _ in range(7):
            begin = process_time()
            counts, cells, visits, tests = table(
                201203, 3, (7,), extra, starts, 16, widths
            )
            times.append(process_time() - begin)
        if reference is None:
            reference = counts
        assert counts == reference
        print(
            "Lift, cells, nodes, comparisons, median CPU",
            extra,
            cells,
            sum(visits),
            tests,
            median(times),
        )


def proof_tests():
    total = primes = 0
    for s in (4, 5, 6, 7):
        q = 3**s
        for high in range(q // 8, q // 8 + 500):
            n = 4 * q * (1 + 2 * high) - 1
            if n <= q**2 or n >= q**3 // 4 or n % 7 != 2:
                continue
            prime = bool(fmpz(n).is_prime())
            assert decision(n, s) == prime
            total += 1
            primes += prime
    print("Additional Lucas controls, primes", total, primes)


if __name__ == "__main__":
    start = process_time()
    compare()
    box()
    proof_tests()
    timing()
    print("Total CPU", process_time() - start)
