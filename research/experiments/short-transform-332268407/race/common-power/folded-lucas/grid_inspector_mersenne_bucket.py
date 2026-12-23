"""Mersenne screening by one short rational interval in the folded square row."""

import resource
from collections import Counter
from math import exp, gcd, log
from random import Random
from time import process_time

from flint import fmpz

from grid_inspector_mersenne_foldsum import ll
from grid_inspector_mersenne_subset import cyclic_rows, square_row
from principal_mersenne_parity_blocks import block_floors

SMALL_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
EXPONENTS = (3, 5, 7, 11, 13, 17, 19, 23)


def fresh_prime(rng):
    while True:
        ell = rng.randrange(2**63 + 1, 2**64, 2)
        if fmpz(ell).is_prime():
            return ell


def bucket(p, ell, b):
    """Return a numerator and denominator for the left endpoint modulo one."""
    marker = (pow(2, p, ell) - 1) * b % ell
    c = p - 1 - p * marker // ell
    denominator = p * ell
    return (p * b + c * ell) % denominator, denominator


def address_window(p, ell, b):
    start, denominator = bucket(p, ell, b)
    m = (1 << p) - 1
    low = m * start // denominator
    high = m * (start + ell) // denominator
    assert high - low == (m - 1) // p + 1
    return low, high


def row_bit(m, row, low, high):
    """The interval is open on the left and closed on the right."""
    doubled = row | (row << m)
    return ((doubled >> (low + 1)) & ((1 << (high - low)) - 1)).bit_count() & 1


def tangent_bit(p, low, high):
    """Four floor sums per block suffice, including for a window crossing zero."""
    m = (1 << p) - 1
    offsets = (high, low, -low - 1, -high - 1)
    value = int(high >= m)
    for origin in range(0, 1 << (p - 1), 1 << (p // 3)):
        sums = block_floors(p, origin, offsets)
        value ^= sum(sums) & 1
    return value


def projected(p, row, ell):
    """Joint projection of the correctly folded row to the small modulus."""
    m = (1 << p) - 1
    period = p * ell
    assert gcd(m, period) == 1
    inverse = pow(-m, -1, period)
    values = [0] * period
    for j in range(m):
        values[j * inverse % period] ^= (row >> j) & 1
    return values


def premature_projection(p, ell):
    """Negative control. Sum the signed squares directly modulo p*ell."""
    m = (1 << p) - 1
    period = p * ell
    inverse = pow(-m, -1, period)
    bins = {0}
    # Each complete period cancels in pairs, including the two terms at zero.
    for j in range(1, (m // 2) % period + 1):
        index = j * j * inverse % period
        bins.symmetric_difference_update((index,))
        bins.symmetric_difference_update((-index % period,))
    return bins


def table_checks():
    checks = 0
    failures = Counter()
    for p in EXPONENTS:
        m = (1 << p) - 1
        row = cyclic_rows(m)[2] if p <= 13 else square_row(m)
        prime = ll(p)
        for ell in SMALL_PRIMES:
            if ell == p or m % ell == 0:
                continue
            direct = premature_projection(p, ell)
            if p <= 13:
                bins = projected(p, row, ell)
            for b in range(1, ell):
                offset, denominator = bucket(p, ell, b)
                expected = row_bit(m, row, *address_window(p, ell, b))
                wrong = (
                    sum((offset + i) % denominator in direct for i in range(ell)) % 2
                )
                failures[prime, expected, wrong] += 1
                if p <= 13:
                    result = (
                        sum(bins[(offset + i) % denominator] for i in range(ell)) % 2
                    )
                    assert result == expected
                    checks += 1
    assert failures == {
        (1, 1, 0): 401,
        (1, 1, 1): 393,
        (0, 0, 1): 117,
        (0, 0, 0): 115,
        (0, 1, 1): 9,
        (0, 1, 0): 1,
    }
    print("Premature fold (prime, exact, premature)", failures)

    # Choose a left boundary near an address, using a full-width prime ell.
    p, ell = 13, 2**64 - 59
    m = (1 << p) - 1
    assert fmpz(ell).is_prime() and ll(p)
    b = -2 * pow(p * m, -1, ell) % ell
    start, period = bucket(p, ell, b)
    assert row_bit(m, square_row(m), *address_window(p, ell, b)) == 1
    assert (
        sum((j - start) % period < ell for j in premature_projection(p, ell)) % 2 == 0
    )
    print("Full-width counterexample p, ell, b", p, ell, b)
    return checks


def reduced():
    rng = Random(216)
    draws = [
        (ell, rng.randrange(1, ell)) for ell in (fresh_prime(rng) for _ in range(256))
    ]
    controls = {11: (23,), 23: (47,)}
    checks = 0
    for p in EXPONENTS:
        m = (1 << p) - 1
        prime = bool(fmpz(m).is_prime())
        assert prime == bool(ll(p))
        if not prime:
            (q,) = controls[p]
            assert q % 4 == 3 and m % q == 0 and (m // q) % 4 == 1
            assert fmpz(q).is_prime() and fmpz(m // q).is_prime()
        row = square_row(m)
        passed = wrapped = 0
        for i, (ell, b) in enumerate(draws):
            low, high = address_window(p, ell, b)
            bit = row_bit(m, row, low, high)
            expected = (
                sum(
                    p * (d * b % ell) // ell == p * (m * b % ell) // ell
                    for d in controls.get(p, (m,))
                )
                % 2
            )
            assert bit == expected
            if i < (8 if p <= 13 else 1):
                start = process_time()
                value = tangent_bit(p, low, high)
                elapsed = process_time() - start
                assert value == bit
                checks += 1
            passed += bit
            wrapped += high >= m
        print(
            "p, prime, passes of 256, wraps, last tangent ms",
            p,
            prime,
            passed,
            wrapped,
            round(1000 * elapsed, 3),
        )
    print("Independent block and projection checks", checks, table_checks())
    start = process_time()
    assert not sum(ll(23) for _ in range(10000))
    print("LL p=23 us", (process_time() - start) * 100)


def target():
    count = 2**64 / log(2**64) - 1.25506 * 2**63 / log(2**63)
    assert count > 1.5e17
    probability = 2 / 76 + 10**18 / (76 * 63 * 1.5e17)
    assert probability < 0.028
    print("Primes floor, uniform false pass bound", int(count), probability)
    tests = 2_032_620
    cutoff = 10
    trial_bound = 0.028
    false_alarm = tests * trial_bound**cutoff
    assert false_alarm < 6.1e-10
    theta = 0.2
    slope = log((1 - trial_bound) / (1 - trial_bound * exp(theta))) / theta
    assert slope < 0.032
    tail = tests * exp(-theta * 400)
    assert tail < 4e-29
    assert 12.8 * 1.032 < 13.28 and 12.8 * (400 + cutoff) < 97517 - 86400
    print(
        "Union, excess slope, prefix tail, chance lower",
        false_alarm,
        slope,
        tail,
        0.500000124861 - false_alarm - tail,
    )
    for p in (332192831, 332237683, 334424399):
        print("p and log2 blocks", p, p - 1 - p // 3)
    rng = Random(763)
    start = process_time()
    for _ in range(1000):
        ell = fresh_prime(rng)
        b = rng.randrange(1, ell)
        numerator, denominator = bucket(334424399, ell, b)
        assert 0 <= numerator < denominator < 2**94
    print("Last ell, b, numerator, denominator", ell, b, numerator, denominator)
    print("Mean endpoint setup us", 1000 * (process_time() - start))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (10, 11))
    start = process_time()
    reduced()
    target()
    print("CPU seconds", process_time() - start)
