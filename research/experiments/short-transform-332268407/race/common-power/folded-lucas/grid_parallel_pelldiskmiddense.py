"""Dense Proth grid, fixed binary remainder and reduced full-width replay."""

from fractions import Fraction
from hashlib import sha256
from math import gcd
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fq_default_ctx, fq_default_poly_ctx, nmod_poly

from grid_parallel_pelldisk import T, prime_segments
from grid_parallel_pelldiskendpoint import polynomial, stride
from grid_parallel_pelldisklog import series
from grid_parallel_pelldiskmid import digest, forward, square_rate
from grid_parallel_pelldiskmiddensecheck import literal
from grid_parallel_pelldiskmidnine import strike
from grid_parallel_pelldiskmidpowers import recover
from grid_parallel_pelldiskmidtheta import unary
from grid_parallel_pelldiskodds import HIGH, LOW
from grid_parallel_pellproject import word
from grid_scalar_double import compile_native
from sieve import prime_stats

Q = 332_192_812
SIZE = 1 << 27
DEGREE = 216
BINARY = 0x1CE66D7D283A28F0F803658E48FD96EA27250CBD74DB780D65C880D
R = polynomial(BINARY, DEGREE + 1)
Z = nmod_poly([0, 1], 2)


def trial(q, size, bound):
    """Solve the linear congruence for each prime, checking by positive powering."""
    assert q % 4 == 0 and 5 <= bound < 1 << 28
    keep = bytearray([1]) * size
    inv = np.array(
        [(-pow(a, -1, 30)) % 30 if gcd(a, 30) == 1 else 0 for a in range(30)],
        dtype=np.int64,
    )
    count, total = 3, 10
    for p in prime_segments(5, bound):
        count += len(p)
        total += int(p.sum())
        inverse = np.ones_like(p)
        for bit in bin(q)[2:]:
            inverse = inverse * inverse % p
            if bit == "1":
                inverse = (inverse + p * (inverse & 1)) >> 1
        step = (1 + p * inv[p % 30]) // 30
        j = (-(1 + inverse) * step) % p
        assert np.all((1 + forward(p, q) * ((1 + 30 * j) % p)) % p == 0)
        strike(keep, j, p)
    assert (count, total) == prime_stats(bound)
    return np.frombuffer(keep, dtype=np.uint8)


def field_and_filter():
    """Check the filter roots and the period of the public labels."""
    field = fq_default_ctx(2, 27, "a")
    a = field.gen()
    assert word_from_poly(field.modulus()) == SIZE + 0x16AD
    assert 7 * 73 * 262657 == SIZE - 1 and fmpz(262657).is_prime()
    assert a ** (SIZE - 1) == 1
    for p in (7, 73, 262657):
        assert a ** ((SIZE - 1) // p) != 1
    x = fq_default_poly_ctx(field).gen()
    check = x**0
    for odd in range(1, 16, 2):
        factor = a**odd
        for _ in range(27):
            check *= x - factor
            factor = factor**2
    assert all(bit == 0 or bit == 1 for bit in check.coeffs())
    assert sum(int(bit == 1) << j for j, bit in enumerate(check.coeffs())) == BINARY
    assert R.gcd(R.derivative()) == 1 and Z.pow_mod(SIZE - 1, R) == 1
    return field


def word_from_poly(poly):
    return sum(int(c) << i for i, c in enumerate(poly.coeffs()))


def dense_sweep(exe, q, count):
    data = run(
        ["rtk", "proxy", exe, str(q), str(count)], capture_output=True, check=True
    )
    assert len(data.stdout) == (count + 7) // 8
    print(data.stderr.decode().strip())
    return data.stdout


def dense_product(q, width):
    """Independently expand the filtered product at reduced precision."""
    stride_size = 1 << (q - 2)
    offset = ((1 << q) - 16) // 120
    size = width * stride_size
    first = series(unary(24, 1, size), size)
    second = series(unary(10, 1, size), size)
    product = first.mul_low(second, size)
    filtered = product.mul_low((R**stride_size).inverse_series_trunc(size), size)
    return stride(product, stride_size, offset, width), stride(
        filtered, stride_size, offset, width
    )


def remainder(data):
    """High-to-low polynomial reduction with a table for each 16-bit carry."""
    assert len(data) % 2 == 0
    corrections = [0]
    bit = BINARY ^ (1 << DEGREE)
    mask = (1 << DEGREE) - 1
    for _ in range(16):
        corrections.extend([x ^ bit for x in corrections])
        bit <<= 1
        if bit >> DEGREE:
            bit ^= BINARY
    value = 0
    for v in reversed(np.frombuffer(data, dtype="<u2")):
        carry = value >> (DEGREE - 16)
        value = ((value << 16) & mask) ^ int(v) ^ corrections[carry]
    return polynomial(value, DEGREE)


def tail_from_remainder(residue, width):
    """Use z^width to position the 216-bit state at the end of the row."""
    assert 0 < width <= SIZE
    start = width - DEGREE
    reduced = (Z.pow_mod((-start) % (SIZE - 1), R) * residue) % R
    return reduced.mul_low(R.inverse_series_trunc(DEGREE), DEGREE)


def read_tags(tail, width, field):
    """Evaluate the 216-bit state at the eight fixed roots and decode."""
    assert 0 < width <= SIZE and tail.degree() < DEGREE
    local = tail.mul_low(R, DEGREE)
    start = width - DEGREE
    odd = []
    for i in range(1, 16, 2):
        point = field.gen() ** i
        value = field.zero()
        for bit in reversed(local.coeffs()):
            value *= point
            if bit:
                value += field.one()
        odd.append(value * point ** (start % (SIZE - 1)))
    return recover(tuple(odd), field)


def reduced(exe, field):
    rng = Random(20261219)
    total = marks = primes = accepted = cases = 0
    for q in (4, 8, 12, 16, 20, 24, 28, 32, 36, 40):
        width = 256
        data = dense_sweep(exe, q, width)
        vector = polynomial(int.from_bytes(data, "little"), width)
        tail = tail_from_remainder(remainder(data), width)
        quotient = vector.mul_low(R.inverse_series_trunc(width), width)
        assert tail == quotient.right_shift(width - DEGREE)
        if q <= 12:
            assert (vector, quotient) == dense_product(q, width)
        for j in range(width):
            n = 1 + ((1 + 30 * j) << q)
            mark = int(vector[j])
            if q <= 16:
                assert mark == literal(n)
            prime = bool(fmpz(n).is_prime())
            assert not prime or mark
            if n > (1 + 30 * j) ** 2:
                assert (pow(3, (n - 1) // 2, n) == n - 1) == prime
            total += 1
            marks += mark
            primes += int(prime)
        # Rebase each short block at j=0 to test recovery with real collisions
        # among representations and with marked composites at small sizes.
        for j in range(0, width, 16):
            row = vector.right_shift(j).truncate(16)
            expected = [k for k in range(16) if row[k]]
            if len(expected) > 8:
                continue
            short = tail_from_remainder(row, 16)
            tags = read_tags(short, 16, field)
            assert tags == sorted(word(field.gen() ** k) for k in expected)
            accepted += len(expected)
            cases += 1
    print(
        "Reduced positions, marks, primes, decoded groups and marks",
        total,
        marks,
        primes,
        cases,
        accepted,
    )
    # Use all 27 address bits, including the final position, and test separation
    # across every supported population. No representation sweep enters this test.
    positions = set()
    for count in range(9):
        for _ in range(16):
            js = rng.sample(range(1, SIZE), count)
            if count and not positions:
                js[0] = SIZE - 1
            residue = sum((Z.pow_mod(j, R) for j in js), nmod_poly([], 2)) % R
            tail = tail_from_remainder(residue, SIZE)
            decoded = read_tags(tail, SIZE, field)
            assert decoded == sorted(word(field.gen() ** j) for j in js)
            positions.update(js)
    print("Synthetic full-width supports, distinct addresses", 144, len(positions))
    return positions


def lookup(exe, tags):
    """Locate all requested tags using one pass through the public sequence."""
    if not tags:
        return {}
    result = run(
        ["rtk", "proxy", exe, "tags", *map(str, tags)],
        capture_output=True,
        check=True,
    )
    observed = dict(tuple(map(int, row.split())) for row in result.stdout.splitlines())
    assert set(observed) == set(tags)
    print(result.stderr.decode().strip())
    return observed


def propose(exe, field, flags, tail, rng):
    """Select one trial survivor from a consistent 27-byte answer."""
    try:
        tags = read_tags(tail, SIZE, field)
    except ValueError:
        return None
    survivors = [j for j in lookup(exe, tags).values() if flags[j]]
    return rng.choice(survivors) if survivors else None


def full_width(exe):
    data = dense_sweep(exe, 4, SIZE)
    count = int(np.bitwise_count(np.frombuffer(data, np.uint8)).sum())
    stamp = sha256(data).hexdigest()
    start = process_time()
    tail = word_from_poly(tail_from_remainder(remainder(data), SIZE))
    seconds = process_time() - start
    print("Full width at q=4, count and mask digest", count, stamp)
    print("Tail, division seconds", hex(tail), seconds)
    assert count == 22_569_904
    assert stamp == "ecbcf77cfa230c533ea3ea8676b1e254cff44dac37d3fce456989054716a12d8"
    assert tail == 0xD1947BE118B490D1B90F8BB9355DA738C15729501D377747DB8359


def model(count):
    """Pointwise minorant for one proposal from the decoded row."""

    def h(x):
        return Fraction(x * (7 - x), 12)

    mean_low, mean_high = count * LOW, count * HIGH
    square = count * square_rate()
    extras = 823897 * (HIGH + square_rate())
    for k in (7, 8):
        d = max(h(x) / (k + 1 - x) for x in range(1, 7))
        c = max(Fraction(1, 4), d)
        for x in range(1, 7):
            assert h(x) <= d * (k + 1 - x)
            for f in range(k + 1 - x):
                assert Fraction(x, x + f) >= h(x) - c * f
        second = Fraction(13, 10)
        base = min(mu * (6 - second * mu) / 12 for mu in (mean_low, mean_high))
        lower = base - c * square - d * extras
        print("Capacity, charges and conditional estimate", k, c, d, float(lower))
        assert (lower > Fraction(1, 2)) == (k == 8)


def prize(exe, field):
    assert Q % 4 == 0 and pow(2, Q, 120) == 16
    ctx.prec = 128
    log2 = arb(2).log() / arb(10).log()
    assert 100000000 < Q * log2
    assert (Q + 32) * log2 < 100000011
    print("Digit bounds", Q * log2, (Q + 32) * log2)
    # The two endpoint tags agree. The first label has a proved zero mark.
    assert (pow(2, Q, 289) + 1) % 289 == 119
    assert pow(17 * (1 + pow(2, Q, 11)), 5, 11) == 10
    start = process_time()
    flags = trial(Q, SIZE, T)
    seconds = process_time() - start
    stamp = digest(flags)
    count = int(flags.sum())
    print(
        "Trial count, first j, seconds and SHA-256",
        count,
        flags.argmax(),
        seconds,
        stamp,
    )
    assert (count, flags.argmax()) == (15624622, 10)
    assert stamp == "d4ee64fb6dbcdbb485cffbb11f9af1488fe3f835c14ae026c6ed8f4de6f5541b"
    model(count)
    # A synthetic pair tests the proposal rule with one eligible label and one
    # possible extra, without assuming either label's actual parity.
    pair = (Z**10 + Z**99) % R
    assert flags[10] and not flags[99]
    assert propose(exe, field, flags, tail_from_remainder(pair, SIZE), Random(1)) == 10
    assert propose(exe, field, flags, polynomial(0, DEGREE), Random(1)) is None


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    field = field_and_filter()
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmiddense")
        positions = reduced(exe, field)
        expected = {word(field.gen() ** j): j for j in positions}
        assert lookup(exe, expected.keys()) == expected
        full_width(exe)
        prize(exe, field)
