"""Benchmark contiguous affine exclusions against the original independent rule checks."""
from collections import Counter
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import ctx, fmpz
import numpy as np

from grid_radial_step import FILE
from grid_radial_walk import PROOF_DIGEST
from grid_reciprocal_flat import SAVED_Y, TRIALS
from grid_reciprocal_flat_theta import levels
from grid_reciprocal_proth import odd_primes
from grid_reciprocal_star_sieve import build, run_screen
from grid_reciprocal_strip_bounds import ANY_ROWS, COUNT, M, ROWS, T
from grid_twin_rectangles import FIRST, SECOND, SHIFT

SOURCE = Path(__file__).with_suffix(".cpp")


def digest(array):
    return sha256(array.tobytes()).hexdigest()


def controls(executable):
    """Check parity compression, block edges, duplicates and row-wide exclusions."""
    edge = np.array([0, 1, 2, 2**20-1, 2**20, 2**20+1, 2**21, 2**27, M-2, M-1, 1])
    moduli = [2, 3, 7, 16381, 16411, 134217757, SAVED_Y]
    assert all(fmpz(p).is_prime() for p in moduli)
    for parity in (0, 1):
        roots = [parity, 0, 2, 37, 0, 134217756, SAVED_Y-1]
        got = run_screen(executable, edge, moduli, roots)
        assert np.array_equal(got, [all(int(t)%p != r for p, r in zip(moduli, roots))
                                    for t in edge])
    wheel = prod(moduli)
    q, slope, root = 101*103, 31, SHIFT
    assert gcd(q*slope, wheel) == 1
    origin = (-pow(q, -1, wheel)-slope*root) % wheel
    draws = np.arange(4096)
    got = run_screen(executable, draws, moduli, [root%p for p in moduli])
    for index, accepted in enumerate(got):
        c = (origin+slope*index) % wheel
        for d in (1, 2, 19, T):
            assert accepted == (gcd(1+q*(c+wheel*d), wheel) == 1)
    print("Boundary and direct-gcd checks", 2*len(edge), 4*len(got))


def parameters():
    assert sha256(FILE.read_bytes()).hexdigest() == PROOF_DIGEST
    assert M == 1 << 28 and SAVED_Y == 153_437_741
    primes = np.concatenate((np.array([2], np.uint32), odd_primes(SAVED_Y).astype(np.uint32)))
    assert primes[-1] == SAVED_Y and len(primes) == 8_626_651
    # Fixed, independent streams keyed by the two corners and their difference.
    roots = np.random.default_rng(FIRST).integers(0, primes, dtype=np.uint32)
    slopes = np.random.default_rng(SECOND).integers(1, primes, dtype=np.uint32)
    draws = np.random.default_rng(SHIFT).integers(0, M, TRIALS, dtype=np.uint64)
    print("Number of prime rules", len(primes))
    print("Root / slope / proposal SHA-256", *(digest(a) for a in (roots, slopes, draws)))
    return primes, roots, slopes, draws


def assign_forms(primes, roots, slopes, offsets):
    """The full row shares a symbol at p. Recover q mod p from its saved step."""
    from grid_radial_walk import saved_step
    q = saved_step()
    table = levels()
    rules = []
    for scale, p, _ in table:
        i = np.searchsorted(primes, p)
        assert primes[i] == p
        rules.append((p, scale, int(q % p)*int(slopes[i])%p, int(roots[i])))
    by_level = Counter()
    for t in offsets.tolist():
        for p, scale, multiplier, root in rules:
            residue = multiplier*(t-root) % p
            assert residue
            if pow(residue, (p-1)//2, p) == 1:
                by_level[p, scale] += 1
                break
    print("Rows assigned by (p,K)", by_level.most_common())
    assert sum(by_level.values()) == ROWS


def main():
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        reference = build(directory)
        trial = build(directory, SOURCE)
        controls(trial)
        start = perf_counter()
        primes, roots, slopes, draws = parameters()
        print("Generation wall seconds", perf_counter()-start)
        masks = []
        for executable in (trial, reference):
            start = perf_counter()
            masks.append(run_screen(executable, draws, primes, roots, benchmark=True))
            print("Screen wall seconds including transport", perf_counter()-start)
        assert np.array_equal(*masks)
    mask = masks[0]
    positions = np.flatnonzero(mask)
    assert (len(positions), positions[ANY_ROWS-1]+1, positions[ROWS-1]+1) == (1472, 31768, 36784)
    print("Accepted, stopping proposals", len(positions),
          *(int(positions[m-1])+1 for m in (ANY_ROWS, ROWS)))
    checksum = digest(np.packbits(mask, bitorder="little"))
    assert checksum == "70f3a1fd93ff67029faa7b9f0ac6c0eecf7277b75e15ea039caca8a40ce9f6ae"
    print("Mask SHA-256", checksum)
    selected = draws[positions[:ROWS]]
    assert len(np.unique(selected))*T == COUNT
    for t in selected[[0, ANY_ROWS-1, -1]]:
        for i in range(0, len(primes), 65536):
            assert not np.any(t % primes[i:i+65536] == roots[i:i+65536])
    print("Initial selected offsets", selected[:4].tolist())
    start = perf_counter()
    assign_forms(primes, roots, slopes, selected)
    print("Assign forms with step reconstruction, wall seconds", perf_counter()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
