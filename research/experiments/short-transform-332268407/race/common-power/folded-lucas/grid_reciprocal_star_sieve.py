"""Stage a wheel screen over uniform 64-bit tickets in their original draw order."""
from math import lcm
from pathlib import Path
from random import Random
from struct import pack_into
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree


SOURCE = Path(__file__).with_suffix(".cpp")
MAX = 2**64-1
V = 2**64-59


def build(directory, source=SOURCE):
    executable = Path(directory)/source.stem
    run(["rtk", "proxy", "clang++", "-std=c++20", "-O3", "-Wall", "-Wextra",
         str(source), "-o", str(executable)], check=True)
    return executable


def run_screen(exe, draws, primes, roots, *, benchmark=False):
    """Keep t iff t mod p differs from the corresponding forbidden root for every p."""
    tickets = np.asarray(draws, dtype="<u8")
    moduli = np.asarray(primes, dtype="<u4")
    residues = np.asarray(roots, dtype="<u4")
    if tickets.ndim != 1 or moduli.ndim != 1 or moduli.shape != residues.shape:
        raise ValueError("Expected vectors with one forbidden residue per prime")
    payload = bytearray(8+tickets.nbytes+8*len(moduli))
    pack_into("<II", payload, 0, len(tickets), len(moduli))
    np.frombuffer(payload, "<u8", len(tickets), 8)[:] = tickets
    rules = np.frombuffer(payload, "<u4", offset=8+tickets.nbytes).reshape(-1, 2)
    rules[:, 0], rules[:, 1] = moduli, residues
    cmd = [str(exe)]
    if benchmark:
        cmd.append("--benchmark")
    answer = run(cmd, input=payload, capture_output=True, check=True)
    if benchmark:
        print(answer.stderr.decode().strip())
    mask = np.frombuffer(answer.stdout, np.uint8)
    if mask.size != tickets.size or (mask > 1).any():
        raise RuntimeError("Invalid wheel mask")
    return mask.astype(bool)


def boundaries(exe):
    """Check unsigned wraparound, including t < r and the final hit below 2^64."""
    rng = Random(151)
    checks = 0
    for p in (2, 3, 11, 257, 65_537, 149_999_957, 4_294_967_291):
        assert fmpz(p).is_prime()
        for r in sorted({0, 1, p//2, p-1}):
            last = MAX-(MAX-r) % p
            draws = [0, 1, MAX-1, MAX, r, r, last, last]
            draws.extend(t for t in (r-1, r+1, last-1, last+1) if 0 <= t <= MAX)
            draws.extend(rng.getrandbits(64) for _ in range(64))
            assert run_screen(exe, draws, [p], [r]).tolist() == [t % p != r for t in draws]
            checks += len(draws)
    print("Single-prime boundary checks", checks)


def wheel_check(exe):
    """Compare a projected offset with actual lifts c and a full-wheel gcd."""
    rng = Random(1100)
    q = 65_537
    primes = np.array(list(small_primes(4096)), dtype=np.int64)
    wheel = fmpz.primorial_ui(4096)*lcm(*range(1, 33)) << 50
    z = fmpz(rng.randrange(int(wheel)))
    offset = (z+V*pow(fmpz(q), -1, wheel)) % wheel
    forbidden = (-remainder_tree(primes, offset)) % primes
    draws = [rng.randrange(V) for _ in range(2048)]
    mask = run_screen(exe, draws, primes, forbidden)
    inverse = pow(fmpz(V), -1, wheel)
    for t, accepted in zip(draws, mask, strict=True):
        c = ((z+t)*inverse) % wheel
        assert accepted == ((1+q*c).gcd(wheel) == 1)
    print("Prime count, direct lifted gcd checks, accepted", len(primes), len(draws), mask.sum())


def benchmark(exe):
    """Use independent uniform forbidden residues, as for a uniform offset by CRT."""
    rng = np.random.default_rng(1100)
    primes = np.array(list(small_primes(2**20)), dtype=np.uint32)
    roots = rng.integers(0, primes, dtype=np.uint32)
    draws = rng.integers(0, V, size=50_000, dtype=np.uint64)
    print("Reduced wheel primes, random tickets", len(primes), len(draws))
    mask = run_screen(exe, draws, primes, roots, benchmark=True)
    # Replay every stage independently using ordinary unsigned remainders.
    remaining = np.arange(len(draws))
    checks = 0
    for p, r in zip(primes, roots, strict=True):
        checks += len(remaining)
        remaining = remaining[draws[remaining] % p != r]
    assert np.array_equal(np.flatnonzero(mask), remaining)
    assert (checks, len(remaining)) == (192_116_478, 2161)
    assert np.array_equal(run_screen(exe, draws[:32], [], []), np.ones(32, bool))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    assert fmpz(V).is_prime()
    with TemporaryDirectory() as directory:
        binary = build(directory)
        benchmark(binary)
        boundaries(binary)
        wheel_check(binary)
