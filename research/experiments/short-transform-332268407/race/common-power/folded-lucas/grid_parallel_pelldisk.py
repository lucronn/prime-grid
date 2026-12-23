"""Construct the shifted grid for a dyadic cover of a quarter disk."""

from hashlib import sha256
from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import ctx, fmpz

from grid_parallel_pellconstant import reduce_moduli, reduce_pairs, tree
from grid_strip_holdout import small_primes
from sieve import prime_stats

M = 332_192_808
SHIFT = M - (1 << 21)
H = 1 << 30
T = (H + 13) // 15
D = 4096
RADIUS_BITS = (M + 30) // 2


def heights(d):
    """Smallest integral upper heights for the open quarter disk, in units of one cell."""
    return [isqrt(d * d - i * i - 1) + 1 for i in range(d)]


def prime_segments(low, high):
    """Primes in (low, high], with blocks small enough to stream into the reduction tree."""
    trial = tuple(small_primes(isqrt(high)))
    for base in range(low + 1, high + 1, 1 << 19):
        size = min(high + 1 - base, 1 << 19)
        flags = np.ones(size, np.bool_)
        for p in trial:
            start = max((-base) % p, p * p - base)
            flags[start::p] = False
        yield base + np.flatnonzero(flags)


def gap_primes():
    steps = heights(D)
    top = max((i + 1) ** 2 + v * v for i, v in enumerate(steps))
    cap = H * top // D**2
    assert H % D**2 == 0 and cap == 1_074_481_472
    count = (cap + 13) // 15 - T
    assert count == 49_310 and (1 + 15 * (T + count - 1)) < cap <= (1 + 15 * (T + count))
    primes = []
    for segment in prime_segments(cap, cap + (1 << 22)):
        primes.extend(segment[segment % 4 == 3].tolist())
        if len(primes) >= count:
            break
    assert len(primes) >= count and primes[count - 1] < 1 << 31
    return [gmp.mpz(p) for p in primes[:count]]


def fingerprint(n):
    return sha256(n.to_bytes((n.bit_length() + 7) // 8, "little")).hexdigest()


def verify_boundary(z, primes, levels):
    """Every overhanging norm is divisible exactly once by a prime congruent to 3 mod 4."""
    assert 0 < z < 1 << (M - SHIFT) and z % 15 == 0
    for t, (p, rem) in enumerate(zip(primes, reduce_moduli(levels, z, True), strict=True), T):
        assert p % 4 == 3 and fmpz(int(p)).is_prime()
        square = p * p
        n = (
            1 + rem * gmp.powmod(2, SHIFT, square) + (1 + 15 * t) * gmp.powmod(2, M, square)
        ) % square
        assert n and n % p == 0


def build_z():
    """Choose z=15u via a single CRT, then verify every gap label modulo its prime squared."""
    primes = gap_primes()
    levels = tree(primes)
    period = levels[-1][0]
    terms = []
    for t, (p, rem) in enumerate(zip(primes, reduce_moduli(levels, period, True), strict=True), T):
        h = 1 + 15 * t
        residue = -gmp.powmod(2, -SHIFT, p) - h * gmp.powmod(2, M - SHIFT, p)
        terms.append((residue * gmp.invert(15 * (rem // p), p) % p, p))
    u, modulus = reduce_pairs(terms)
    assert modulus == period and period.bit_length() < M - SHIFT - 4
    z = 15 * (u % period)
    verify_boundary(z, primes, levels)
    print(
        "Gap primes, range, distinct heights",
        len(primes),
        primes[0],
        primes[-1],
        len(set(heights(D))),
    )
    print(
        "CRT modulus bits, z bits, trailing zeros",
        period.bit_length(),
        z.bit_length(),
        gmp.bit_scan1(z),
    )
    print("z SHA-256", fingerprint(z))
    assert z.bit_length() == 1_479_417 and z % 64 == 57
    assert fingerprint(z) == "b6f3e8a0bdb6926b4d0ccdde09b1b9cc1c31a088a69739280db7a3ffa9bff97f"
    return z


def even_exceptions(flags, z, p, root):
    """Keep earlier flags at exact even valuations, starting with the root modulo p²."""
    square = p * p
    original = flags[root::square]
    keep = original.copy()
    modulus = square
    exponent = 2
    last = root
    while last < T:
        exponent += 1
        modulus *= p
        k = (1 + int(z % modulus) * pow(2, SHIFT, modulus)) % modulus
        power = pow(2, M, modulus)
        t = -(k + power) * pow(15 * power, -1, modulus) % modulus
        assert t % (modulus // p) == last
        if t >= T:
            break
        indices = slice((t - root) // square, None, modulus // square)
        source = original[indices]
        keep[indices] = bytes(len(source)) if exponent % 2 else source
        last = t
    return keep


def sieve(z):
    """Count the trial survivors and all squared-prime incidences through the list length."""
    flags = bytearray([1]) * T
    count, total = 0, 0
    repeated = []
    small_odd = []
    for segment in prime_segments(5, T):
        count += len(segment)
        total += int(segment.sum())
        primes = [gmp.mpz(p) for p in segment.tolist()]
        residues = reduce_moduli(tree(primes), z, True)
        for p, residue in zip(primes, residues, strict=True):
            square = p * p
            r = -1 - gmp.powmod(2, -M, square) - residue * gmp.powmod(2, SHIFT - M, square)
            t = int(r * gmp.invert(15, square) % square)
            step = int(p)
            first = t % step
            if step % 24 == 17 and step % 5 in (2, 3):
                small_odd.append((step, first))
            if t < T:
                assert (
                    1
                    + residue * gmp.powmod(2, SHIFT, square)
                    + (1 + 15 * t) * gmp.powmod(2, M, square)
                ) % square == 0
                keep = even_exceptions(flags, z, step, t)
                repeated.append((step, t, (T - 1 - t) // (step * step) + 1))
            flags[first::step] = bytes((T - 1 - first) // step + 1)
            if t < T:
                flags[t :: step * step] = keep
    assert (count + 3, total + 10) == prime_stats(T)
    print("All small valuations even", flags.count(1))
    assert flags.count(1) == 8_774_195
    for p, t, size in repeated:
        flags[t :: p * p] = bytes(size)
    mask = np.packbits(np.frombuffer(flags, np.uint8), bitorder="little").tobytes()
    print(
        "Trial primes above 5, survivors, first, last",
        count,
        flags.count(1),
        flags.index(1),
        flags.rindex(1),
    )
    print(
        "Squared-prime incidences, primes, largest",
        sum(row[2] for row in repeated),
        len(repeated),
        repeated[-1],
    )
    print("Survivor SHA-256", sha256(mask).hexdigest())
    assert flags.count(1) == 8_334_407
    assert (
        sha256(mask).hexdigest()
        == "3fabf20416a22319eb32b3cbd464428ba102696fd3186c40a244603b6d0b0838"
    )
    return mask, small_odd


def exclude_small(z, small_odd):
    """For every possible small p, exclude p*N_t being a square at all its multiples."""
    tests = []
    for ell in small_primes(317):
        if ell <= 5:
            continue
        residues = np.zeros(ell, dtype=bool)
        residues[np.arange(ell) ** 2 % ell] = True
        a = (1 + int(z % ell) * pow(2, SHIFT, ell)) % ell
        b = pow(2, M, ell)
        tests.append((ell, a, b, residues))
    tested = depth = 0
    for start in range(0, len(small_odd), 1024):
        primes, first = np.array(small_odd[start : start + 1024], dtype=np.int64).T
        sizes = (T - 1 - first) // primes + 1
        ends = np.cumsum(sizes)
        p = np.repeat(primes, sizes)
        t = np.repeat(first, sizes) + p * (np.arange(ends[-1]) - np.repeat(ends - sizes, sizes))
        assert np.all((t >= 0) & (t < T))
        tested += len(t)
        for i, (ell, a, b, residues) in enumerate(tests, 1):
            n = (a + b * (1 + 15 * t)) % ell
            keep = residues[(p * n) % ell]
            p, t = p[keep], t[keep]
            if not len(t):
                depth = max(i, depth)
                break
        assert not len(t)
    print(
        "Small p, tested positions, last required test", len(small_odd), tested, tests[depth - 1][0]
    )
    assert (len(small_odd), tested, tests[depth - 1][0]) == (262891, 10889788, 107)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the disk grid")
    ctx.threads = 1
    start = process_time()
    z = build_z()
    print("Setup CPU seconds", process_time() - start)
    mask, small_odd = sieve(z)
    exclude_small(z, small_odd)
    print("Total CPU seconds", process_time() - start)
