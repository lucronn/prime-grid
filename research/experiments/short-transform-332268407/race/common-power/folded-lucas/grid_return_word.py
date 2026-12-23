"""Single-bit controls for paired powers on common Proth exponents."""

from math import gcd, lcm
from time import process_time

from flint import fmpz


def residues(n):
    values = [1]
    x = 3
    while x != 1:
        values.append(x)
        x = 3 * x % n
    return values


def check_batch(m, k, labels):
    half = 1 << (m - 1)
    odd = (1 << k) - 1
    orbits = []
    hits = 0
    for d in labels:
        assert 0 < d < 2**m and odd % d == 0
        n = 1 + (d << m)
        assert n % 24 == 17
        prime = bool(fmpz(n).is_prime())
        x = pow(3, half, n)
        y = pow(3, half << k, n)
        assert (x * pow(3, odd * half, n)) % n == y
        assert gcd(x + y, n) == (n if prime else 1)
        values = residues(n)
        order = len(values)
        assert (order & -order) <= 2**m
        assert ((order & -order) == 2**m) == prime
        orbits.append(values)
        hits += prime

    p = lcm(*(len(orbit) // (len(orbit) & -len(orbit)) for orbit in orbits))
    period = p * 2**m
    bits = bytearray(period)
    for orbit in orbits:
        length = len(orbit)
        for v in range(period):
            bits[v] ^= (orbit[v % length] ^ orbit[(v << k) % length]) & 1

    # Compare every pair of bits separated by half a period.
    shift = period // 2
    assert all(bits[v] ^ bits[v + shift] == hits % 2 for v in range(shift))
    doubled = bits + bits
    shortest = doubled.find(bits, 1)
    assert ((shortest & -shortest) == 2**m) == bool(hits % 2)
    if hits % 2:
        # All odd starting exponents, separately in each class modulo p.
        for e0 in range(1, 2*p, 2):
            traces = set()
            for e in range(e0, period, 2*p):
                word = 0
                for i in range(m - 1):
                    word = 2 * word + bits[(e << i) % period]
                traces.add(word)
            assert len(traces) == half

        # Each prefix gives a different row as the final challenge varies.
        for i in range(1, m):
            step = 1 << (m - 1 - i)
            offsets = range(half, 2*half, step)
            rows = {bytes(doubled[start:start + shift]) for start in offsets}
            assert len(rows) == 1 << i
    print(m, labels, hits, p, period, shortest, "endpoint bit", bits[half])
    return period


if __name__ == "__main__":
    start = process_time()
    cases = ((4, (1, 7, 13)), (5, (5,)), (6, (1, 7, 13)),
             (7, (5, 35)), (7, (5, 65)), (8, (1, 7)), (10, (1, 13)))
    checks = sum(check_batch(m, 12, labels) for m, labels in cases)
    m = 332_192_810
    print("Exponents checked", checks)
    print("Total cut width", m * (m - 1) // 2)
    print("CPU seconds", process_time() - start)
