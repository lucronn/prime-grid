"""Signed gap parity by continued fractions, divisor sums and an even-section map."""

from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_diffusion_cycles import direct as primitive_points
from proth_diffusion_half import endpoints
from proth_diffusion_transport import collision
from proth_diffusion_walk import EXPONENT


def odd_divisors(number):
    assert number > 0
    divisors = [1]
    for prime, exponent in fmpz(number).factor():
        if prime != 2:
            divisors = [d*int(prime)**j for d in divisors for j in range(exponent+1)]
    return divisors


def index(gap, modulus):
    residue = gap % modulus
    return min(residue, modulus-residue)//2


def direct(d, r, modulus):
    """Count each positive middle once, with the odd lead first."""
    target = d << (2*r)
    result = exact = 0
    for b in range(2, isqrt(target)+1, 2):
        product = target-b*b
        for a in odd_divisors(product):
            gap = abs(product//a-a)
            result ^= 1 << index(gap, modulus)
            exact += gap == 1
    return result, exact


def run_weights(r, modulus):
    """Include unreduced triples by filling the integer shears of each state."""
    target = 58 << (2*r)
    root = isqrt(target)
    result = exact = visits = 0
    for h in (1, 29):
        start, stop = endpoints(root, h)
        a, b = start
        while True:
            digit = (root+b)//a
            fixed = (a, b) in (start, stop)
            # Interior shears occur in opposite-sign pairs at fixed endpoints.
            for j in range(1, digit):
                middle = b-j*a
                if middle == 0 or (fixed and middle < 0):
                    continue
                other = (target-middle*middle)//a
                if (a-other) % 2:
                    assert other > a+1
                    result ^= 1 << index(other-a, modulus)
                    visits += 1
            if (a, b) == stop:
                break
            b = digit*a-b
            other = (target-b*b)//a
            gap = abs(other-a)
            if gap % 2:
                result ^= 1 << index(gap, modulus)
                exact += gap == 1
                visits += 1
            a = other
    return result, exact, visits


def seed(d, modulus):
    size = modulus//4
    boundary = 0
    for t in range(1, isqrt(d)+1):
        for a in odd_divisors(d-t*t):
            boundary ^= 1 << index(a, modulus)
    factors = {n: odd_divisors(n) for n in range(1, d, 2)}
    matrix = np.zeros((size, size), dtype=np.uint8)
    for n in factors:
        for a in factors[n]:
            for b in factors[d-n]:
                matrix[index(a, modulus), index(b, modulus)] ^= 1
    return boundary, matrix


def step_map(size):
    """Indices for the two preimages of the first half of the transfer."""
    i, k = np.ogrid[:size, :size]
    source = np.where((i-k) % 2, abs(i-k), i+k+1)
    return i, source//2


def project(matrix):
    bits = np.bitwise_xor.reduce(matrix, axis=1)
    return int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")


def compressed(d, width, check=False):
    """Return the stable histogram for r >= 2^(width-3)."""
    assert width >= 3 and d > 0 and d % 2 == 0
    odd_part = d//(d & -d)
    assert isqrt(odd_part)**2 != odd_part
    modulus = 1 << width
    size = modulus//4
    result, matrix = seed(d, modulus)
    lookup = step_map(size)
    for turn in range(1, size+1):
        previous = matrix
        directed = (previous ^ previous[:, ::-1])[lookup]
        matrix = directed ^ directed.T
        if check:
            expected = np.zeros_like(previous)
            for i, j in zip(*np.nonzero(previous)):
                a, b = 2*int(i)+1, 2*int(j)+1
                for x in (a-2*b, a+2*b):
                    k = index(x, modulus)
                    expected[i, k] ^= 1
                    expected[k, i] ^= 1
            assert np.array_equal(matrix, expected)
        if turn % 2 == 0:
            bits = project(matrix)
            if turn == size:
                assert bits == 0
            result ^= bits
    return result


def fold(bits, width):
    folded = 0
    for i in range(1 << (width-2)):
        if bits >> i & 1:
            folded ^= 1 << index(2*i+1, 1 << (width-1))
    return folded


def path_checks():
    visits = 0
    for r in range(3, 14):
        bits, exact, count = run_weights(r, 256)
        assert (bits, exact) == direct(58, r, 256)
        assert exact % 2 == fmpz(1+(232 << (2*r))).is_prime()
        if r == 5:
            assert exact == 2
        visits += count
    print("Double-checked weighted triples and scales", visits, 11)
    assert 1+(94 << 12) == 5**2*15_401
    assert direct(94, 5, 256)[1] == 3
    assert len(primitive_points(385_025)) == 2


def scale_checks():
    comparisons = 0
    for d in (6, 10, 12, 20, 28, 40, 58, 88):
        for width in range(3, 7):
            bits = compressed(d, width, check=True)
            start = 1 << (width-3)
            for r in range(start, start+3):
                assert bits == direct(d, r, 1 << width)[0]
                comparisons += 1
    print("Independent stabilized divisor comparisons", comparisons)


def target():
    r = (EXPONENT-3)//2
    assert (1 << (30-3)) <= r < (1 << (31-3))
    previous = None
    for width in range(3, 12):
        start = process_time()
        bits = compressed(58, width)
        if previous is not None:
            assert fold(bits, width) == previous
        previous = bits
        size = 1 << (width-2)
        payload = bits.to_bytes((size+7)//8, "little")
        print("Width, parity ones, data, CPU seconds", width, bits.bit_count(),
              hex(bits) if width <= 9 else sha256(payload).hexdigest(),
              round(process_time()-start, 5), flush=True)
    collision()
    assert 1 << (8-3) <= 45
    assert 1 << (22-3) <= 787_375 < 1_359_129 < r
    assert (1+29*pow(2, 2*1_359_129+3, 3_527**2)) % (3_527**2) == 9_120_822
    assert 9_120_822 % 3_527 == 0 and 3_527 % 4 == 3


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    path_checks()
    scale_checks()
    target()
    print("Total CPU seconds", round(process_time()-start_time, 4))
