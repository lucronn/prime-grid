"""Odd-order certificates and rational-function controls for quartic labels."""

from collections import defaultdict
from itertools import product
from math import prod
from time import process_time

from flint import fmpz


def certificate(y, primes, n):
    q = prod(primes)
    return pow(y, q, n) == 1 and prod(pow(y, q // p, n) - 1 for p in primes) % n != 0


def trials(primes):
    q = prod(primes)
    t = 8 * q
    n = 1 + t**4
    assert fmpz(n).is_prime() and all(fmpz(p).is_prime() for p in primes)
    poly = {
        sum(a * t**i for i, a in enumerate(row)) % n
        for row in product(range(-1, 2), repeat=4)
    }
    factors = {
        prod(p for p, bit in zip(primes, mask) if bit)
        for mask in product(range(2), repeat=len(primes))
    }
    seeds = {a * b % n for a, b in product(poly, factors)} - {0}
    powers = defaultdict(list)
    for a in seeds:
        powers[pow(a, q, n)].append(a)
    hits = set()
    for bucket in powers.values():
        for b in bucket:
            inv = pow(b, -1, n)
            for a in bucket:
                z = a * inv % n
                if certificate(z, primes, n):
                    hits.add(z)
    if len(primes) == 1:
        direct = set()
        for b in seeds:
            inv = pow(b, -1, n)
            for a in seeds:
                z = a * inv % n
                if z != 1 and pow(z, q, n) == 1:
                    direct.add(z)
        assert hits == direct
    print("Trial", primes, "pairs", len(seeds) ** 2, "distinct successes", len(hits))
    for seed in range(2, 17):
        y = pow(seed, (n - 1) // q, n)
        if certificate(y, primes, n):
            break
    else:
        raise AssertionError("No positive control")
    for p in primes:
        assert not certificate(pow(y, p, n), primes, n)
        if (p + 1) & p == 0:
            z = pow(y, q // p, n)
            orbit = [z]
            for _ in range(p.bit_length()):
                orbit.append(orbit[-1] ** 2 % n)
            assert orbit[-1] == z and len(set(orbit)) == p.bit_length()


def reduced():
    # Actual quartic products of small listed Mersenne primes, even outside
    # the descent hypotheses. Here we independently enumerate possible splits.
    tests = primes = splits = 0
    for mask in product(range(2), repeat=4):
        row = tuple(p for p, bit in zip((3, 7, 31, 127), mask) if bit)
        if not row:
            continue
        q = prod(row)
        f = 8 * q
        n = 1 + f**4
        prime = bool(fmpz(n).is_prime())
        tests += 1
        primes += prime
        proper = any(n % (1 + a * f) == 0 for a in range(1, f))
        splits += proper
        for seed in range(2, 17):
            y = pow(seed, (n - 1) // q, n)
            if certificate(y, row, n):
                assert prime or proper
                assert pow(y * f, q, n) == pow(f, q, n)
                break
        else:
            assert not prime
    print("Reduced", tests, "primes", primes, "splits", splits)


def bounds():
    t = 332_192_811
    p = 82_589_933
    b_inputs = 2 * (83_048_200 - p) + 3 + 256 + 43
    for b in (64, 256, 1024, b_inputs, 27_682_731):
        gap = ((t - 5) // (4 * (b + 2)) - 1).bit_length() - 1
        assert 4 * (1 + (2**gap + 1) * (b + 2)) < t
        width = (4 * (b + 2)).bit_length()
        assert 2**width > 4 * (b + 2)
        forced = gap * (p // (gap + width))
        print("bits, gap, width, large states", b, gap, width, forced)
    for j in range(1, 300):
        x = 2 * j + 1
        l = x**4 - 2
        a, b = 0, 1
        for _ in range(100):
            assert (a + b) % 16 in (0, 1, 15)
            a, b = b, (l * b - a) % 16


if __name__ == "__main__":
    start = process_time()
    bounds()
    reduced()
    for row in (
        (3,),
        (7,),
        (31,),
        (3, 7, 127),
        (7, 31, 127),
        (14_680_063, 18_874_367, 109_051_903),
    ):
        trials(row)
    print("CPU seconds", round(process_time() - start, 3))
