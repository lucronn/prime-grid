"""Sample harmonic progression primes and exact signs in the first quarter of band 84."""

from hashlib import sha256
from math import gcd
from random import Random

from flint import fmpz
from gmpy2 import jacobi
import numpy as np

from gfn_progression_gram import ALLOWED, PERIOD
from gfn_progression_marks import negatives, packed
from gfn_shift_four import SIZE, axis


START = 1 << 59
LENGTH = START//4
BLOCKS = LENGTH//PERIOD
TRIALS = 1 << 19
ROWS = 24_576
PAIRS = 65_536
OBSERVED = (45_453, 2_078_505, 839, 5_690_547)


def positions(start=START, length=LENGTH, seed=202612210533):
    offsets = [r for r in range(PERIOD) if gcd(((start+r) << 24)+1, PERIOD) == 1]
    assert len(offsets) == ALLOWED
    blocks = length//PERIOD
    rng = Random(seed)
    accepted = []
    for _ in range(TRIALS):
        k = start+PERIOD*rng.randrange(blocks)+rng.choice(offsets)
        if rng.randrange(k) >= start:
            continue
        q = (k << 24)+1
        if fmpz(q).is_prime():
            assert q.bit_length() == 84 and start <= k < start+length
            assert gcd(q, PERIOD) == 1 and pow(2, (q-1)//2, q) == 1
            accepted.append(k)
    return np.array(accepted, dtype="<u8")


def sign_sample(start, length, seed):
    """Draw positions, rows and pairs on three consecutive seeds in band 84."""
    left, left_factors = axis(237377, 247389)
    right, right_factors = axis(219468, 228725)
    ks = positions(start, length, seed)
    m = len(ks)
    assert m > 0
    ranks = np.random.default_rng(seed+1).integers(SIZE*SIZE, size=ROWS, dtype="<u4")
    pairs = np.random.default_rng(seed+2).integers(ROWS, size=(PAIRS, 2), dtype="<u4")
    digests = tuple(sha256(values).hexdigest() for values in (ks, ranks, pairs))
    for name, digest in zip(("k", "ranks", "pairs"), digests, strict=True):
        print(name, digest)
    prime_masks = {2: 0}

    def axis_mask(factors):
        mask = 0
        for p in factors:
            if p not in prime_masks:
                prime_masks[p] = negatives(p, ks)
            mask ^= prime_masks[p]
        return mask

    left_masks = [axis_mask(row) for row in left_factors]
    right_masks = [axis_mask(row) for row in right_factors]
    parity = packed(ks & 1)
    indices = [divmod(rank, SIZE) for rank in ranks.tolist()]

    def mismatch(i):
        x, y = indices[i]
        return parity ^ left_masks[x] ^ right_masks[y]

    signed = np.empty(ROWS, dtype="<i4")
    positive = 0
    for i, (x, y) in enumerate(indices):
        mask = mismatch(i)
        signed[i] = m-2*mask.bit_count()
        checks = range(m) if i in (0, ROWS-1) else (i % m,)
        for j in checks:
            k = int(ks[j])
            symbol = jacobi(left[x]*right[y], (k << 24)+1)
            assert (symbol != 1-2*(k & 1)) == bool((mask >> j) & 1)
    for first, second in pairs.tolist():
        distance = (mismatch(first) ^ mismatch(second)).bit_count()
        positive += max(0, m-2*distance)
    print("Prime masks, direct comparisons, distinct k", len(prime_masks), 2*m+ROWS-2,
          len(set(ks.tolist())))
    shortfall = np.maximum(0, -signed)
    stats = m, int(shortfall.sum()), int(shortfall.max()), positive
    print("Retained, deficit, maximum, positive", *stats)
    return stats, digests, signed


def measure_band(start, length, seed):
    return sign_sample(start, length, seed)[0]


def measure():
    observed = measure_band(START, LENGTH, 202612210533)
    assert observed == OBSERVED


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact sign checks")
    measure()
