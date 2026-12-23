"""Check an exact binary Fourier fold and the limits of compressed samples."""

from math import gcd
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly, nmod_poly

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectmoment import root_lists


def exact_fold(n, roots, primitive):
    """Sum the dilations of the binary root polynomial, one per opposite pair."""
    shifts = np.arange(1, (n + 1) // 2, dtype=np.int64)
    if primitive:
        shifts = shifts[np.gcd(shifts, n) == 1]
    result = np.zeros(n, dtype=np.uint8)
    for x in roots:
        # Each x permutes residues, so the indexed XOR has no repeated index.
        result[x * shifts % n] ^= 1
    return result


def double_fold(n, roots):
    """Try to fold all the opposite pairs together via a single polynomial."""

    def multiply(v):
        result = np.zeros_like(v)
        for shift in roots:
            result ^= np.roll(v, shift)
        return result

    half = np.arange(n, dtype=np.int64) * ((n + 1) // 2) % n
    here = np.zeros(n, dtype=np.uint8)
    after = np.zeros_like(here)
    after[0] = 1
    for bit in bin((n - 1) // 2)[2:]:
        # Squaring in F_2[X]/(X^n-1) doubles each coefficient address.
        low, high = here[half], after[half]
        middle = low ^ high
        if bit == "0":
            here, after = multiply(low), middle
        else:
            here, after = middle, multiply(high)
    result = here ^ after
    result[0] ^= 1
    return result


def linear_fold(n, roots):
    """Independent recurrence for a small-case check of the doubling code."""
    prev = np.zeros(n, dtype=np.uint8)
    curr = np.zeros(n, dtype=np.uint8)
    curr[roots] = 1
    result = curr.copy()
    for _ in range(2, (n + 1) // 2):
        nxt = prev.copy()
        for x in roots:
            nxt ^= np.roll(curr, x)
        prev, curr = curr, nxt
        result ^= curr
    return result


def examples():
    failures = []
    total = primes = visits = 0
    for a in range(2, 20, 4):
        for b in range(1, 13, 4):
            n = 1 + (3**b << a)
            if n >= 2**20:
                continue
            roots = root_lists(n)[0]
            prime = int(fmpz(n).is_prime())
            total += 1
            primes += prime
            visits += n
            for primitive in (False, True):
                actual = exact_fold(n, roots, primitive)
                target = np.arange(n, dtype=np.int64) > 0
                if primitive:
                    target &= np.gcd(np.arange(n, dtype=np.int64), n) == 1
                assert np.array_equal(actual, target & bool(prime))
            folded = double_fold(n, roots)
            if n < 4000:
                assert np.array_equal(folded, linear_fold(n, roots))
            if prime:
                assert folded[0] == 0 and folded.sum() == n - 1
            if folded[1] != prime:
                failures.append(n)
            print(
                "Label, prime, folded weight, coefficient at one",
                n,
                prime,
                int(folded.sum()),
                int(folded[1]),
            )
    assert sorted(failures) == [3073, 49153, 78733]
    print("Labels, primes, residues, false prime bits", total, primes, visits, failures)


def powers(n):
    """Write the n powers of a primitive root as binary column vectors."""
    cyclotomic = nmod_poly(list(map(int, fmpz_poly.cyclotomic(n))), 2)
    modulus = cyclotomic.factor()[1][0][0]
    bits = sum(int(c) << i for i, c in enumerate(modulus))
    degree = modulus.degree()
    x = 1
    columns = []
    for _ in range(n):
        columns.append(x)
        x <<= 1
        if x >> degree:
            x ^= bits
    assert x == 1 and len(set(columns)) == n
    return columns, degree


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def orbit(n):
    k = 1
    residue = 2 % n
    while residue not in (1, n - 1):
        k += 1
        residue = residue * 2 % n
    return k


def rank_checks():
    squarefree = missing = impossible = 0
    for n in [*range(3, 96, 2), 193, 433]:
        exponents = [x for x in range(1, (n + 1) // 2) if gcd(x, n) == 1]
        values, degree = powers(n)
        d = orbit(n)
        groups = []
        covered = set()
        for a in exponents:
            if a in covered:
                continue
            z = a
            for _ in range(d):
                covered.add(min(z, n - z))
                z = z * 2 % n
            columns = [values[a * x % n] ^ values[-a * x % n] for x in exponents]
            groups.append(
                [
                    sum(((col >> bit) & 1) << j for j, col in enumerate(columns))
                    for bit in range(degree)
                ]
            )
        assert len(groups) * d == len(covered) == len(exponents)
        rows = [row for group in groups for row in group]
        parity = (1 << len(exponents)) - 1
        dim = rank(rows)
        if any(n % (q * q) == 0 for q in range(2, n)):
            assert rank([*rows, parity]) == dim + 1
            impossible += 1
        else:
            squarefree += 1
            assert dim == len(exponents)
            for j in range(len(groups)):
                reduced = [
                    row for i, group in enumerate(groups) if i != j for row in group
                ]
                assert rank(reduced) == dim - d
                assert rank([*reduced, parity]) == dim - d + 1
                missing += 1
        if n in (13, 25, 91, 193, 433):
            print(
                "Period, classes, orbit, rank, rank with parity",
                n,
                len(groups),
                d,
                dim,
                rank([*rows, parity]),
            )
    print(
        "Squarefree periods, class deletions, impossible periods",
        squarefree,
        missing,
        impossible,
    )


def scaled_primes():
    count = 0
    for a in range(6, 66, 4):
        for b in range(5, 42, 4):
            n = 1 + (3**b << a)
            if not fmpz(n).is_prime():
                continue
            d = n - 1
            for p in (2, 3):
                while d % p == 0 and pow(2, d // p, n) in (1, n - 1):
                    d //= p
            assert (n - 1) % (12 * d) == 0
            assert pow(2, d, n) in (1, n - 1)
            print("Scaled prime, classes, orbit", n, (n - 1) // (2 * d), d)
            count += 1
    assert count == 9


def grid_bounds():
    ctx.prec = 100
    log3 = arb(3).log() / arb(2).log()
    assert A + B * log3 > 332_192_812
    assert A + B * log3 + 4 * (SIDE - 1) * (1 + log3) + 1 < 332_277_508
    assert A >= 4 and A % 2 == 0 and B >= 3 and B % 2 == 1
    assert 5 * 332_277_508 < 26 * 2**26
    assert 2 * 5_997_837 > 5 * 2**21
    print("Primitive sample dimension exceeds 2^332192810 per squarefree label")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    grid_bounds()
    rank_checks()
    scaled_primes()
    examples()
    print("Replay CPU seconds", process_time() - start)
