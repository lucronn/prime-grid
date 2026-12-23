"""Test binary projections of the product of Lucas traces, without large search jobs."""

from itertools import product
from math import gcd, lcm, prod

import numpy as np
from flint import fmpz, nmod_poly

from principal_mersenne import pooled

X = nmod_poly([0, 1], 2)
EXPONENTS = (7, 11)
LABELS = tuple((1 << p) - 1 for p in EXPONENTS)
WIDTH = sum(EXPONENTS)


def trace_product(first, last):
    state = 4
    result = 1
    for j in range(last - 1):
        if j >= first - 2:
            result *= state
        state = state * state - 2
    return result


def field_test():
    # A degree-p polynomial with no linear factors dividing X^(2^p)-X
    # is irreducible when p is prime.
    samples = [(5, 2), (7, 1), (11, 2), (17, 3)]
    fields = {}
    for p, k in samples:
        f = X**p + X**k + 1
        assert f(0) and f(1) and X.pow_mod(1 << p, f) == X
        fields[p] = f
    for batch in ([5], [5, 7], [7, 11], [11], [11, 17], [17]):
        c = trace_product(batch[0], batch[-1])
        modulus = prod(fields[p] for p in batch)
        found = (X.pow_mod(fmpz(c), modulus) + 1).gcd(modulus)
        hits = [p for p in batch if found % fields[p] == 0]
        assert hits == [p for p in batch if fmpz((1 << p) - 1).is_prime()]
        assert pooled(batch)[0] == prod((1 << p) - 1 for p in hits)
        print("Binary polynomial", batch, "hits", hits)


def changed_exponent(c, p):
    """Switch one divisibility answer while leaving all other labels alone."""
    period = 32 * lcm(*((1 << d) - 1 for d in range(1, WIDTH + 1) if d % p))
    label = (1 << p) - 1
    target = 1 if c % label == 0 else 0
    multiple = (target - c) * pow(period, -1, label) % label
    changed = c + multiple * period
    assert changed % label == target and changed != c
    assert changed >> 128 == c >> 128 and changed % 32 == c % 32
    for other in LABELS:
        if other != label:
            assert changed % other == c % other
    return changed


def matrix_test(c):
    # Every degree-d binary matrix has a monic minimal polynomial of degree <= d.
    # Test all such polynomials through 11, including repeated factors and zero roots.
    changes = [changed_exponent(c, p) for p in EXPONENTS]
    detected = [0, 0]
    tested = 0
    for d in range(1, 12):
        for bits in range(1 << d, 2 << d):
            f = nmod_poly([(bits >> i) & 1 for i in range(d + 1)], 2)
            for j, p in enumerate(EXPONENTS):
                # Cancel X^(c-d) on the invertible part. X^d kills the zero part.
                different = X.pow_mod(changes[j] - c + d, f) != X**d % f
                supported = (X.pow_mod(1 << p, f) + X).gcd(f).degree() >= p
                assert different == supported
                detected[j] += int(different)
            tested += 1
    print("Monic polynomials checked", tested, "detecting each switch", detected)


def insert_row(pivots, row):
    bits = int.from_bytes(np.packbits(row, bitorder="little"), "little")
    while bits:
        pos = bits.bit_length() - 1
        if pos not in pivots:
            pivots[pos] = bits
            return
        bits ^= pivots[pos]


def cut_test(c):
    # Replace exactly two consecutive 18-bit words inside the real trace product.
    offset = 900
    base = c & ~(((1 << (2 * WIDTH)) - 1) << offset)
    modulus = prod(LABELS)
    factors = [next(q for q in range(2, m + 1) if m % q == 0) for m in LABELS]
    units = [(modulus // m) * pow(modulus // m, -1, m) for m in LABELS]
    residues = np.array([sum(u * e for u, e in zip(digits, units)) % modulus
                         for digits in product(*(range(q) for q in factors))], dtype=np.int64)
    left = residues * pow(2**WIDTH, -1, modulus) % modulus
    right = (-residues - (base * pow(2**offset, -1, modulus)) % modulus) % modulus
    assert len(set(left)) == len(set(right)) == prod(factors)
    parity, empty = {}, {}
    for a in left:
        combined = (base % modulus + (((int(a) << WIDTH) + right) % modulus)
                    * pow(2, offset, modulus)) % modulus
        hits = np.zeros(len(right), dtype=np.uint8)
        for m in LABELS:
            divisors = np.gcd(combined, m)
            assert np.all((divisors == 1) | (divisors == m))
            hits += divisors == m
        insert_row(parity, hits % 2)
        insert_row(empty, hits == 0)
    assert len(parity) == sum(q - 1 for q in factors) + len(factors) % 2
    assert len(empty) == prod(q - 1 for q in factors)
    print("Cut rows, entries, parity and empty ranks", len(left), len(left)**2,
          len(parity), len(empty))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    field_test()
    actual = trace_product(*EXPONENTS)
    print("Actual product bits and gcds", actual.bit_length(), [gcd(actual, m) for m in LABELS])
    matrix_test(actual)
    cut_test(actual)
