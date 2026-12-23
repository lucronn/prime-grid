"""A reproducible full-size draw represented by its CRT residues and a short lift."""
from hashlib import sha256
from math import lcm
from random import Random
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import ctx, fmpz
import numpy as np

from grid_radial_walk import PROOF_DIGEST
from grid_radial_step import FILE
from grid_reciprocal_proth import odd_primes
from grid_reciprocal_star_bounds import ANY_ROWS, ROWS, T, TRIALS, Y
from grid_reciprocal_star_sieve import build, run_screen


SEED = 1317041
SHIFT = 4_945_900  # From grid_reciprocal_ten_screen.parameters() for the saved q.


def parameters():
    """Sample U=-z-v/q mod W in mixed representation. This is a fixed replay."""
    assert sha256(FILE.read_bytes()).hexdigest() == PROOF_DIGEST
    rng = Random(SEED)
    while True:
        v = rng.randrange(2**63, 2**64)
        if fmpz(v).is_prime():
            break
    primes = np.concatenate((np.array([2], np.uint32), odd_primes(Y).astype(np.uint32)))
    # The least nonnegative CRT solution U0 modulo P has the given residues.
    # U=U0+lift*P, where P is the primorial through Y.
    residues = np.random.Generator(np.random.PCG64(SEED)).integers(0, primes, dtype=np.uint32)
    limit = lcm(*range(1, T+1)) << SHIFT
    lift = rng.randrange(limit)
    draws = np.array([rng.randrange(v) for _ in range(TRIALS)], dtype=np.uint64)
    digest = sha256(residues.astype("<u4", copy=False).tobytes())
    digest.update(lift.to_bytes((limit.bit_length()+7)//8, "little"))
    digest.update(v.to_bytes(8, "little"))
    digest.update(draws.astype("<u8", copy=False).tobytes())
    print("Prime count, v, lift bits, input SHA-256", len(primes), v, lift.bit_length(),
          digest.hexdigest())
    assert len(primes) == 8_444_396 and v == 9_415_805_680_645_231_613
    assert digest.hexdigest() == "147a0ceeafe380009bf8af662dac7cd4d750176dd3ddc534a59f7a7fefa88375"
    return primes, residues, draws


def check(primes, residues, draws, accepted):
    indices = np.flatnonzero(accepted)
    assert len(indices) >= ROWS
    print("Accepted proposals, first 959 and 1100 stop at",
          len(indices), *(int(indices[m-1])+1 for m in (ANY_ROWS, ROWS)))
    print("Initial selected offsets", draws[indices[:4]].tolist())
    digest = sha256(np.packbits(accepted, bitorder="little").tobytes()).hexdigest()
    print("Mask SHA-256", digest)
    assert digest == "535be13667baa95a930263cd0a9841c66d1921c443d3ca0143de97f1219baf03"
    assert (len(indices), indices[ANY_ROWS-1]+1, indices[ROWS-1]+1) == (1455, 32690, 37651)
    assert len(set(draws[indices[:ROWS]].tolist())) == ROWS
    # Equal labels would force equal offsets modulo the full primorial, larger than v.
    assert len(primes) > 64 and T < Y
    # Check sample winners and rejected rows with independent native remainders.
    selected = indices[[0, ANY_ROWS-1, ROWS-1, -1]]
    rejected = np.flatnonzero(~accepted)[[0, 1, 2, 3]]
    for index in np.concatenate((selected, rejected)):
        hit = any((draws[index] % primes[start:start+65_536] ==
                   residues[start:start+65_536]).any()
                  for start in range(0, len(primes), 65_536))
        assert bool(accepted[index]) != hit


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        exe = build(directory)
        start = perf_counter()
        primes, residues, draws = parameters()
        ready = perf_counter()
        accepted = run_screen(exe, draws, primes, residues, benchmark=True)
        done = perf_counter()
        check(primes, residues, draws, accepted)
        print("Wall seconds for generation, wheel, checks (compile excluded)",
              ready-start, done-ready, perf_counter()-done)
