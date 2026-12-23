"""Independent row certificates for the two production Jacobi wheel masks."""

from hashlib import sha256
from itertools import islice
from math import isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz


HEIGHT = 166_096_417
POWER = 209_590_343


def wheel():
    bound = 2**20
    prime = bytearray(b"\x01")*(bound+1)
    for p in range(2, isqrt(bound)+1):
        if prime[p]:
            start = p*p
            prime[start::p] = bytes((bound-start)//p+1)
    values = [p for p in range(7, bound+1, 2) if prime[p] and p % 8 in (1, 7)]
    assert len(values) == 41_003
    return values


def columns(primes, drop, negative, positive):
    for p in primes:
        # Divide the linear polynomial by its slope. The Legendre argument
        # now runs over consecutive integers, with zero at most once for p
        # longer than the interval. Exclude every interval containing zero.
        slope = 8*pow(3, POWER-1-drop, p)
        center = (pow(2, HEIGHT, p)-1)**2*pow(slope, -1, p) % p
        first = (center-negative) % p
        last = first+negative+positive
        if first == 0 or last >= p:
            continue
        modulus = fmpz(p)
        reference = fmpz(center).jacobi(modulus)
        assert reference and modulus.is_prime()
        vector = bytes(fmpz(v).jacobi(modulus) != reference
                       for v in range(first, last+1))
        assert vector[negative] == 0
        yield p, vector[:negative]+vector[negative+1:]


def row_certificate(data, height):
    # Packing only. Each integer represents one nonzero offset across primes.
    width = len(data)
    signs = np.frombuffer(b"".join(v for _, v in data), dtype=np.uint8)
    packed = np.packbits(signs.reshape(width, height).T, axis=1, bitorder="little")
    rows = [int.from_bytes(row, "little") for row in packed]
    basis = {}
    for raw in rows:
        row = raw | (1 << width)
        while row:
            index = (row & -row).bit_length()-1
            assert index < width, "Inconsistent right hand side"
            if index not in basis:
                basis[index] = row
                break
            row ^= basis[index]
        assert row, "Dependent offset row"
    assert len(basis) == height and max(basis) == width-1
    answer = 0
    for index in sorted(basis, reverse=True):
        row = basis[index]
        bit = ((row >> width) ^ (row & answer).bit_count()) & 1
        answer |= bit << index
    assert all((row & answer).bit_count() % 2 for row in rows)
    return [entry for i, entry in enumerate(data) if (answer >> i) & 1]


def complement_search(stream):
    flip = bytes.maketrans(bytes([0, 1]), bytes([1, 0]))
    seen = {}
    for p, vector in stream:
        if p > 347_951:
            break
        assert 0 in vector, "A single-prime solution appeared first"
        opposite = vector.translate(flip)
        if opposite in seen:
            return [(seen[opposite], opposite), (p, vector)]
        seen.setdefault(vector, p)
    raise AssertionError("Missing complementary pair")


def verify(chosen, drop, negative, positive, expected):
    primes = [p for p, _ in chosen]
    modulus = prod(primes)
    raw_degree = 1+sum(p-1 for p in primes)
    reduced = raw_degree//2+sum(p % 8 == 7 for p in primes) % 2
    result = len(primes), max(primes), modulus.bit_length(), raw_degree, reduced
    assert result == expected, result
    # A second expression for the constant and period, modulo the product.
    head = (pow(4, HEIGHT, modulus)-pow(2, HEIGHT+1, modulus)+1) % modulus
    step = 8*pow(3, POWER, modulus)*pow(3**(drop+1), -1, modulus) % modulus
    conductor = fmpz(modulus)
    for k in range(-negative, positive+1):
        actual = fmpz((head+k*step) % modulus).jacobi(conductor)
        assert actual == (1 if k == 0 else -1), k
    assert fmpz((head+modulus*step) % modulus).jacobi(conductor) == 1
    wrong = chosen[0][1].count(1)
    assert wrong
    checksum = sha256(",".join(map(str, primes)).encode("ascii")).hexdigest()
    print("Conductor metrics, signs checked, first-prime deletions", result,
          negative+positive+1, wrong)
    print("Prime list SHA-256", checksum)


def check(primes, drop, negative, positive, width, expected):
    log_two, log_three = arb(2).log(), arb(3).log()
    assert (POWER-1)*log_three < 2*HEIGHT*log_two < POWER*log_three
    ratio = ((2*HEIGHT-3)*log_two-(POWER-1-drop)*log_three).exp()
    upper = 2*ratio if drop == 3 else 23*ratio/16
    assert negative < ratio < negative+1 and positive < upper < positive+1
    data = list(islice(columns(primes, drop, negative, positive), width))
    assert len(data) == width
    rank = negative+positive
    chosen = row_certificate(data, rank)
    print("Drop, rank, columns, last pivot prime", drop, rank, width, data[-1][0])
    verify(chosen, drop, negative, positive, expected)
    if drop == 3:
        pair = complement_search(columns(primes, drop, negative, positive))
        assert [p for p, _ in pair] == [264_391, 347_951]
        verify(pair, drop, negative, positive, (2, 347_951, 37, 612_341, 306_170))


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(128):
        primes = wheel()
        check(primes, 3, 9, 18, 28, (15, 409, 117, 3761, 1880))
        check(primes, 7, 729, 1049, 1782, (889, 42_337, 12_645, 20_213_513, 10_106_756))
