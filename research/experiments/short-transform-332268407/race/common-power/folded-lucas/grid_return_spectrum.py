"""Extract prime tags by adding the odd Fourier bins of a periodic sign signal."""

from hashlib import sha256
from math import gcd, isqrt, lcm, log, prod, sqrt
from statistics import median
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_return_control import DIGEST, SCREEN, SURVIVORS
from grid_return_mixed import matching_labels
from grid_return_supply import H, M, BLOCKS, make_grid, primes_through


def parity_cycle(n, h):
    stride = pow(3, h, n)
    x = 1
    signs = []
    while True:
        signs.append(2 * (x % 2) - 1)
        x = stride * x % n
        if x == 1:
            return np.asarray(signs, dtype=np.int8)


def folded_spectrum(cycles, tags, width):
    # Average the full periodic signal at t modulo width. Each individual
    # cycle gives a mean on gcd(length, width) classes, even when the joint
    # period is too big to accumulate directly.
    folded = np.zeros(width)
    for cycle, tag in zip(cycles, tags):
        step = gcd(len(cycle), width)
        means = cycle.reshape(-1, step).mean(axis=0)
        folded += tag * np.tile(means, width // step)
    return np.fft.fft(folded) / width


def experiments():
    h = 2**12 - 1
    sizes = (4, 6, 8, 10, 12)
    for m in sizes:
        width = 1 << m
        numbers = [1 + d * width for d in (1, 7, 13, 91) if d < width]
        assert all(h % ((n - 1) // width) == 0 for n in numbers)
        flags = [int(fmpz(n).is_prime()) for n in numbers]
        assert [int(pow(3, (n - 1) // 2, n) == n - 1) for n in numbers] == flags
        cycles = [parity_cycle(n, h) for n in numbers]
        tags = [1 << i for i in range(len(numbers))]
        expected = sum(t * flag for t, flag in zip(tags, flags))
        spectrum = folded_spectrum(cycles, tags, width)
        odd = spectrum[1::2]
        assert abs(odd.sum() - expected) < 1e-10
        joint = lcm(width, *map(len, cycles))
        if joint <= 65536:
            signal = sum(t * np.resize(c, joint) for t, c in zip(tags, cycles))
            frequencies = np.fft.fft(signal) / joint
            assert np.max(np.abs(frequencies[::joint // width] - spectrum)) < 1e-10
        prefix = sum(t * np.resize(c, width) for t, c in zip(tags, cycles))
        truncated = np.fft.fft(prefix)[1::2].sum() / width
        assert abs(truncated - (prefix[0] - prefix[width // 2]) / 2) < 1e-10
        print("m, cycle lengths, joint length, exact and prefix tags",
              m, list(map(len, cycles)), joint, expected, round(truncated.real))

        for n, flag, cycle in zip(numbers, flags, cycles):
            if flag:
                assert len(cycle) == width
                assert np.array_equal(cycle[:width // 2], -cycle[width // 2:])
                modes = np.abs(np.fft.fft(cycle)[1::2]) / width
                assert min(modes) > 0 and abs(modes @ modes - 1) < 1e-12
                assert max(modes) <= (3 + log(n)) * sqrt(n) / width
            else:
                assert len(cycle) % width != 0


def time_spectrum():
    m, h = 8, 4095
    width = 1 << m
    labels = [1 + width * d for d in (1, 7, 13, 91)]
    tags = [1, 2, 4, 8]

    def full_read():
        cycles = [parity_cycle(n, h) for n in labels]
        return round(folded_spectrum(cycles, tags, width)[1::2].sum().real)

    def direct():
        return sum(t for t, n in zip(tags, labels) if pow(3, (n - 1) // 2, n) == n - 1)

    times = {full_read: [], direct: []}
    for repeat in range(6):
        for method in (times if repeat % 2 else reversed(times)):
            start = process_time()
            for _ in range(100):
                result = method()
                assert result == 13
            times[method].append((process_time() - start) / 100)
    full, simple = median(times[full_read]), median(times[direct])
    print("Four inputs, spectral and direct CPU microseconds, ratio", full*1e6, simple*1e6, full/simple)


def search():
    first = M + 361
    first += (11 - first) % 12
    length = 2_000_000
    last = first + 12 * (length - 1)
    flags = np.ones(length, dtype=bool)
    trial = primes_through(isqrt(4 * last + 3))
    for p in trial[2:]:
        for offset, stride in ((first, 12), (2 * first + 1, 24), (4 * first + 3, 48)):
            begin = -offset * pow(stride, -1, p) % p
            flags[begin::p] = False
    primes = (4 * (first + 12 * np.flatnonzero(flags)) + 3).tolist()
    print("Triples", len(primes), first, last)
    rows, cols = make_grid()
    row_at = {value: i for i, value in enumerate(rows)}
    col_at = {value: j for j, value in enumerate(cols)}
    axis = prod(BLOCKS[:13]) * 5
    mask = SCREEN.read_bytes()
    assert sha256(mask).hexdigest() == DIGEST
    assert int.from_bytes(mask, 'little').bit_count() == SURVIVORS
    matches = list(matching_labels(primes))
    controls = []
    for d, q in matches:
        a = gcd(axis, d)
        i, j = row_at[a], col_at[d // a]
        if mask[1024*i + j//8] & (1 << (j % 8)):
            s, r = (q - 3)//4, (q - 1)//2
            assert all(all(v % p for p in trial if p*p <= v) for v in (s, r, q))
            assert s > M + 360 and H % r and pow(2, s, r) == 1 and pow(3, r, q) == 1
            assert (1 + pow(2, M, q) * rows[i] * cols[j]) % q == 0
            controls.append((i, j, q))
    assert len(set((i, j) for i, j, _ in controls)) == len(controls)
    print("Matches and controls", len(matches), len(controls))
    return sorted(controls)


def check_overlaps():
    # Compare ordinary and reflected column overlaps using literal phase vectors.
    count = 0
    for m in (4, 6, 8):
        for d in (1, 7, 13):
            n = 1 + (d << m)
            prime = bool(fmpz(n).is_prime())
            g = pow(3, 4095, n)
            x = np.arange(n, dtype=np.int64)
            unit = np.exp(2j * np.pi * x / n)
            exponents = [s * 2**k for k in range(m - 1) for s in (1, -1)]
            residues = np.asarray([pow(g, e, n) for e in exponents])
            vectors = unit[np.multiply.outer(residues, x) % n]
            direct = vectors @ vectors.conj().T / n
            reflected = vectors @ vectors.T / n
            assert np.allclose(direct, residues[:, None] == residues[None, :], atol=1e-11)
            assert np.allclose(reflected, residues[:, None] + residues[None, :] == n, atol=1e-11)
            if prime:
                assert np.allclose(direct, np.eye(len(exponents)), atol=1e-11)
                expected = np.zeros_like(reflected)
                expected[-2, -1] = expected[-1, -2] = 1
                assert np.allclose(reflected, expected, atol=1e-11)
            assert (abs(reflected[-2, -1]) > 0.5) == prime
            count += 2 * len(exponents)**2
    print("Ordinary and reflected overlaps", count)


def bounds():
    assert H == 2**360 - 1 and M == 332_192_810
    assert SCREEN.stat().st_size == 6144 * 1024 and SURVIVORS == 10_188_143
    # Use ln(2) < 7/10, sqrt(p) < 2^(m/2+177) and d < 2^353.
    assert 30 + 7 * (M + 353) < 10 * 2**28
    bits = M // 2 - 177 - 28
    print("Individual bin upper bound, 2 to the power", -bits)
    print("Minimum exponents for partial sum and energy", bits - 1, 2 * bits - 1)
    # All possible 64-bit odd primes with v2(p-1) or v2(p+1) at least 61.
    primes = [(k << 61) + s for k in range(1, 9) for s in (-1, 1)
              if (k << 61) + s < 2**64 and fmpz((k << 61) + s).is_prime()]
    assert primes == [2**61 - 1]
    print("Maximum word-size valuations, minimum log2 extension", primes, M - 61)
    assert 332_192_807 == M - 3 and (M - 4) % 2 == 0
    assert 32 * (M - 6) > 16 * (M - 4)
    print("Minimum field bits with sub-threshold characteristic", 16 * (M - 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    ctx.threads = 1
    experiments()
    time_spectrum()
    check_overlaps()
    bounds()
    controls = search()
    assert len(controls) == 30
    print("Sorted row, column and divisor", controls)
    print("Remaining after excluding these controls", SURVIVORS - len(controls))
