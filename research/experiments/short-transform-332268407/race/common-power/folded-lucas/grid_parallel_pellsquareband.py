"""Evaluate a short-operand band of the positive square on the actual Proth mask."""

from hashlib import sha256
from math import isqrt
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import gmpy2 as gmp
import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_parallel_pellpositivesquare import BITS, M, code, threshold
from grid_radial_crowd_transfer import COUNT, ELIGIBLE, EXPONENT, STOP
from grid_radial_crowd_transfer import remaining_mask as previous
from grid_record_pixels import GRID
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes
from proth_eta_artin import clear

END = STOP + (1 << 24)
BLOCK = 1 << 22
REMAINING = 4_788_331
PAIR_HASH = "0430039b46c728a9588fc954afadc3b7f77f6c694475df49e04c762998995bf8"
MASK_HASH = "1ea0db473b97e5d9c48fae0c9a9dd02be8044cb88d4d240bba5b1f5584297aa2"


def pixels():
    page = GRID.with_name("Explore Prime Grid.html").read_text()
    start = page.index("function sieveRow(")
    sieve = page[start : page.index("\n}", start) + 2]
    for high in range(STOP + BLOCK, END + 1, BLOCK):
        raw = viewer_sieve(
            END,
            sieve
            + f"""
          process.stdout.write(primeProgression({high},{BLOCK},1));
        """,
        )
        flags = np.frombuffer(raw, np.uint8)[::-1]
        assert len(flags) == BLOCK
        yield (high - BLOCK + 1 + np.flatnonzero(flags)).astype(np.uint64)


def project(before):
    """Scan the entire first-operand band once with the viewer and the native transposed screen."""
    counts = 0
    hits = []
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "proth_eta_band34")
        for primes in pixels():
            counts += len(primes)
            result = run(
                ["rtk", "proxy", exe, "--grid"],
                input=before + primes.tobytes(),
                check=True,
                capture_output=True,
            )
            words = np.frombuffer(result.stdout, np.uint64)
            hits.extend((int(word) % COUNT, int(word) // COUNT) for word in words)
    return counts, hits


def independent(before):
    """Use a separate segmented sieve, Fermat inversion and direct positive-power checks."""
    bases = list(small_primes(isqrt(END)))
    hits = []
    count = 0
    for start in range(STOP + 1, END + 1, BLOCK):
        flags = bytearray([1]) * BLOCK
        for p in bases:
            first = (-start) % p
            flags[first::p] = bytes((BLOCK - 1 - first) // p + 1)
        for offset in np.flatnonzero(np.frombuffer(flags, np.uint8)):
            p = start + int(offset)
            count += 1
            r = p - int(gmp.powmod(2, p - 1 - M, p))
            if r >= 3 * COUNT or r % 3 != 2:
                continue
            t = r // 3
            if before[t // 8] & (1 << (t % 8)):
                hits.append((t, p))
    return count, hits


def full_width(t, q):
    """Construct the two signed inverse partners via one small Euclidean division each."""
    r = 2 + 3 * t
    n = (gmp.mpz(r) << M) + 1
    modulus = gmp.mpz(1) << BITS
    assert 3 * n < modulus or n % 3 == 2
    limit = threshold(n, BITS)
    matches = 0
    for sign in (1, -1):
        k = (-sign * (1 + r * pow(2, M, q)) * pow(2, -BITS, q)) % q
        if sign < 0 and k == 0:
            k = q  # Lift the negative quotient to its positive representative modulo X.
        b, remainder = divmod(sign * n + k * modulus, q)
        assert not remainder and 0 < b < modulus
        assert (q * b - sign * n) % modulus == 0
        active = 1 < b and 20 * b < 3 * modulus and b % 3 != 0
        if active and code(q) + code(b) <= limit:
            matches += 1
            assert sign == 1 and k == 0 and b * q == n
    return matches


def verify(before, hits):
    last = STOP
    for t, q in hits:
        assert last < q <= END and fmpz(q).is_prime()
        assert 0 <= t < COUNT and before[t // 8] & (1 << (t % 8))
        assert (1 + (2 + 3 * t) * pow(2, EXPONENT, q)) % q == 0
        last = q
    after = clear(before, hits)
    remaining = int.from_bytes(after, "little").bit_count()
    print("New pairs, distinct hits, remaining", len(hits), len({t for t, _ in hits}), remaining)
    assert remaining == ELIGIBLE - len({t for t, _ in hits}) == REMAINING
    data = b"".join(pack("<IQ", t, q) for t, q in hits)
    assert sha256(data).hexdigest() == PAIR_HASH and sha256(after).hexdigest() == MASK_HASH
    print("Pairs and new mask SHA-256", sha256(data).hexdigest(), sha256(after).hexdigest())
    print("Sample", hits[:3], hits[-1])
    return after


def remaining_mask():
    """Rebuild the selection in memory without compiling the viewer comparison."""
    before = previous()
    count, hits = independent(before)
    assert count == 710_415
    return verify(before, hits)


def main():
    assert M == EXPONENT == 332_192_807 and STOP == 18_005_071_521
    assert 3 * COUNT < STOP < END < STOP * STOP
    ctx.threads = 1
    before = previous()
    start = perf_counter()
    count, hits = project(before)
    middle = perf_counter()
    assert count == 710_415 and (count, hits) == independent(before)
    print(
        "Primes, viewer projection and independent seconds",
        count,
        middle - start,
        perf_counter() - middle,
    )
    verify(before, hits)
    t, q = hits[0]
    controls = full_width(t, q), full_width(t + 1, q)
    assert controls == (1, 0)
    print("First match, nearby control", *controls)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    main()
