"""Compute the disk parity without the endpoint matrix and check a full-size cutoff."""

from math import isqrt
from statistics import median
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz

from grid_parallel_pelldisk import RADIUS_BITS, SHIFT, H, M, T, build_z, fingerprint
from grid_parallel_pelldiskendpoint import endpoint_marks
from grid_parallel_pelldisketa import multiply
from grid_parallel_pelldiskfold import direct_count
from grid_strip_holdout import small_primes

CUTOFF = 83_048_206


def least_root(odd, bits):
    """Lift an inverse square root at 2, then take the smallest of the four roots."""
    assert odd % 8 == 1 and bits >= 3
    precision = 2
    inv = gmp.mpz(1)
    while precision < bits - 1:
        precision = min(2 * precision - 1, bits - 1)
        square = gmp.f_mod_2exp(inv * inv, precision + 1)
        correction = (3 - odd * square) // 2
        inv = gmp.f_mod_2exp(inv * correction, precision)
    root = gmp.f_mod_2exp(odd * inv, bits - 1)
    root = min(root, (gmp.mpz(1) << (bits - 1)) - root)
    assert gmp.f_mod_2exp(root * root - odd, bits) == 0
    return root


def prize_cutoff():
    """For every label K+B*l, 0 <= l < H, exclude all scales j >= CUTOFF."""
    z = build_z()
    assert z % 2 == 1 and z.bit_length() < M - SHIFT
    assert SHIFT % 2 == 0 and SHIFT - 1 > RADIUS_BITS
    assert M + H.bit_length() - 1 == 2 * RADIUS_BITS and H == 2**30
    assert 1 + 15 * (T - 1) < H
    first = 2 * CUTOFF + 3
    # At e > RADIUS_BITS, a = 1 and the exact valuation SHIFT is even.
    last = RADIUS_BITS
    assert first % 2 == last % 2 == 1 and first <= last
    b_bits = (2 * RADIUS_BITS - first + 1) // 2
    precision = b_bits + 32
    assert precision <= min(SHIFT - last, first - 2)
    limit = 1 << (RADIUS_BITS - first + 1)
    assert (limit, b_bits) == (32, 83_048_212)
    print("Initial scales, retained scales, b bit bound", RADIUS_BITS - 1, CUTOFF, b_bits)
    for v in range(-limit, limit):
        if v % 8 != 7:
            continue
        if v < 0 and isqrt(-v) ** 2 == -v:
            # Necessarily b² = -v. Then v_2(N-1) = 2e-2.
            assert 2 * first - 2 > SHIFT
            continue
        root = least_root(-v, precision)
        assert root.bit_length() > b_bits
        print("v, least root bits, SHA-256", v, root.bit_length(), fingerprint(root))


def triangular_slice(modulus, residue, stop):
    """Λ_{modulus,residue} ψ, using the two signed odd-root progressions."""
    root = int(least_root(1 + 8 * residue, modulus.bit_length() + 2))
    limit = isqrt(8 * (modulus * stop + residue) + 1)
    result = 0
    for start in (root, 4 * modulus - root):
        for a in range(start, limit + 1, 4 * modulus):
            index = ((a * a - 1) // 8 - residue) // modulus
            result |= 1 << index
    return result


def scale_bits(step, shift, labels):
    """Return packed contributions at the requested l values, one word per scale."""
    stride, offset = step // 8, (shift - 1) // 8
    last = labels[-1]
    power = 1
    while power <= offset + stride * last:
        modulus = min(8 * power, stride)
        start, residue = divmod(offset - power, modulus)
        hop = stride // modulus
        stop = start + hop * last
        sliced = triangular_slice(modulus, residue, stop)
        dilation = 8 * power // modulus
        product = 0
        for b in range(1, isqrt(8 * (stop // dilation) + 1) + 1, 2):
            product ^= sliced << (dilation * ((b * b - 1) // 8))
        bits = 0
        for i, label in enumerate(labels):
            index = start + label * hop
            if index >= 0:
                bits |= ((product >> index) & 1) << i
        yield bits
        power *= 4


def direct_marks(step, shift, count):
    bits = 0
    for part in scale_bits(step, shift, range(1, 15 * count, 15)):
        bits ^= part
    return [(bits >> i) & 1 for i in range(count)]


def inverse_coefficients(shift, length):
    """List [t^n] Ψ(t)^shift by recursive binary section, independently of scale_bits."""

    def recurse(exponent, values):
        if len(values) <= 1:
            return values
        if exponent % 2:
            product = bytearray(len(values))
            for i in range(isqrt(2 * len(values)) + 1):
                position = i * (i + 1) // 2
                for j in range(len(values) - position):
                    product[j + position] ^= values[j]
            values = product
        values[::2] = recurse(exponent // 2, values[::2])
        values[1::2] = recurse(exponent // 2 - 4, values[1::2])
        return values

    seed = bytearray(length)
    seed[0] = 1
    return recurse(shift, seed)


def check_scales(step, shift, last):
    """Check each scale by formal inversion, decoding and literal representations."""
    offset, stride = (shift - 1) // 8, step // 8
    coefficients = inverse_coefficients(shift, offset + stride * last + 1)
    delta = sum(1 << (a * a) for a in range(1, isqrt(last) + 1, 2))
    parts = list(scale_bits(step, shift, range(last + 1)))
    for j, part in enumerate(parts):
        samples = 0
        for label in reversed(range(last + 1)):
            index = offset + stride * label - 4**j
            samples = multiply(samples, delta, last + 1)
            if index >= 0:
                samples ^= coefficients[index]
        assert samples == part
    for label in range(last + 1):
        n = shift + step * label
        expected = [0] * len(parts)
        for c in range(1, isqrt(n // 8) + 1):
            remainder = n - 8 * c * c
            if isqrt(remainder) ** 2 == remainder:
                j = (c & -c).bit_length() - 1
                expected[j] ^= 1
        assert expected == [(part >> label) & 1 for part in parts]
    print("Step, shift, labels, scale checks", step, shift, last + 1, len(parts) * (last + 1))


def sieve(step, shift, count):
    """Ordinary progression sieve and an independent square-divisor flag."""
    low, period = step + shift, 15 * step
    top = low + period * (count - 1)
    prime = bytearray([1]) * count
    squarefree = bytearray(prime)
    for p in small_primes(isqrt(top)):
        if p <= 5:
            continue
        first = -low * pow(period, -1, p) % p
        if low + first * period == p:
            first += p
        prime[first::p] = bytes(len(prime[first::p]))
        square = p * p
        first = -low * pow(period, -1, square) % square
        squarefree[first::square] = bytes(len(squarefree[first::square]))
    return list(prime), squarefree


def measure(function, *args):
    times = []
    for _ in range(3):
        start = process_time()
        result = function(*args)
        times.append((process_time() - start) * 1000)
    return result, median(times)


def benchmark(step, shift, count):
    args = step, shift, count
    marks, direct_ms = measure(direct_marks, *args)
    (primes, squarefree), sieve_ms = measure(sieve, *args)
    for label, bit in enumerate(marks):
        n = shift + step * (1 + 15 * label)
        assert n % 240 == 17
        assert bit == direct_count(n) % 2
        assert bit * squarefree[label] == primes[label] == int(fmpz(n).is_prime())
    print("Step, shift, labels, raw marks, primes", *args, sum(marks), sum(primes))
    print("Direct and sieve CPU ms", round(direct_ms, 4), round(sieve_ms, 4))
    if step > 256:
        low = next(scale_bits(step, shift, range(1, 15 * count, 15)))
        lost = [i for i, prime in enumerate(primes) if prime and (low >> i) & 1]
        assert lost
        print(
            "Primes lost without scale zero, first example",
            len(lost),
            shift + step * (1 + 15 * lost[0]),
        )
        return
    timings = {}
    for h in (8, 16, 32, 64, 128, 256):
        if h > step:
            break
        (reference, _), elapsed = measure(endpoint_marks, *args, h)
        assert marks == [int(reference[i]) for i in range(count)]
        timings[h] = round(elapsed, 4)
    print("Endpoint CPU ms by block", timings)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.threads = 1
    for step, shift in ((16, 1), (256, 1), (256, 241), (4096, 3841)):
        check_scales(step, shift, min(256, 65536 // step))
    for args in ((16, 1, 128), (256, 1, 64), (256, 241, 64), (4096, 3841, 64), (65536, 61441, 64)):
        benchmark(*args)
    prize_cutoff()
