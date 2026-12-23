"""Replay the sieve, fixed diagonal and reduced predictor without a prize-size search.

Run from this directory with one CPU thread:
  env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
    uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 \
    --with python-flint==0.9.0 --with numpy==2.5.5 python -B grid_selection_check.py
"""
from hashlib import sha256
from math import gcd, sqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import is_prime

import grid_diagonal_holdout as diagonal
from grid_affine_projection import LIMIT, SEED, inverse_draw
from grid_affine_support import LINES, WIDTH
from grid_strip_holdout import BLOCK, CUTOFF, LAST, Score, small_primes


def projection():
    """Recover each progression's congruences and independently rebuild both masks."""
    primes = np.array([p for p in small_primes(LIMIT) if p > 19], dtype=np.int64)
    rng = np.random.default_rng(SEED)
    digest = sha256()
    survivors = 0
    for _ in range(LINES):
        hits = rng.integers(primes)
        slopes = rng.integers(primes)
        constants = inverse_draw(primes, hits, slopes)
        # No prime in this draw divides both the start and the step.
        assert not np.any((slopes == 0) & (constants == 0))
        excluded = np.zeros(WIDTH, dtype=np.uint8)
        for p, a, b in zip(primes.tolist(), constants.tolist(), slopes.tolist(), strict=True):
            if b:
                first = -a*pow(b, -1, p) % p
                excluded[first::p] |= 1 if p % 256 == 1 else 2
        survivors += int(np.count_nonzero(excluded == 0))
        for mask in (excluded == 0, excluded < 2):
            digest.update(np.packbits(mask, bitorder="little"))
    assert digest.hexdigest() == "7634520fc38313dea0f14f74ed14f5b0f355ca7312b724e7bab04214f357cd4c"
    assert survivors == 14_571_843
    print("Positions, eliminated, surviving", LINES*WIDTH, LINES*WIDTH-survivors, survivors)

    # At distance d, two positions are independent modulo p unless p divides d.
    # In that case they share one test, multiplying joint survival by p/(p-1).
    probability = np.prod(1-1/primes)
    mean = WIDTH*probability
    joint_ratio = np.ones(WIDTH)
    for p in primes.tolist():
        joint_ratio[p::p] *= p/(p-1)
    pairs = np.arange(WIDTH-1, 0, -1, dtype=float)
    variance = mean*(1-probability) + 2*probability**2 * (pairs @ (joint_ratio[1:]-1))
    # A common divisor wipes out an entire line. Its survivor count is zero,
    # so conditioning on no common divisor divides both raw moments by P(live).
    live = np.prod(1-1/primes.astype(float)**2)
    for name, event in (("All draws", 1), ("No common divisor in screen", live)):
        expected = LINES*mean/event
        sd = sqrt(LINES*((variance+mean**2)/event-(mean/event)**2))
        print(name, "expected survivors, SD, deviation in SDs",
              round(expected, 2), round(sd, 2), round((survivors-expected)/sd, 4))


def prime_flags(values):
    """Check each reduced integer with FLINT and independently with GMP."""
    def check(n):
        prime = bool(fmpz(n).is_prime())
        assert prime == bool(is_prime(n))
        return prime

    result = np.fromiter((check(int(n)) for n in values.flat), bool, count=values.size)
    return result.reshape(values.shape)


def diagonal_check():
    """Keep the winning displacement fixed on two contiguous extensions of the grid."""
    diagonal.original()
    step = diagonal.STEP
    start = diagonal.FIRST
    size = 2*diagonal.ROWS
    assert size % BLOCK == 0
    offsets = [(sign*z, sign*(z+diagonal.WINNER))
               for z in diagonal.signed_offsets() for sign in (-1, 1)]
    assert len({h % step for pair in offsets for h in pair}) == 2*len(offsets)
    inverses = [(p, pow(step, -1, p)) for p in small_primes(CUTOFF) if step % p]
    score = Score()
    for left, right in offsets:
        a, b = 1+start*step+left, 1+start*step+right
        assert min(a, b) > LAST
        if gcd(a, step) != 1 or gcd(b, step) != 1:
            continue
        keep = np.ones(size, dtype=bool)
        for p, inverse in inverses:
            keep[-a*inverse % p::p] = False
            keep[-b*inverse % p::p] = False
        rows = np.flatnonzero(keep)
        source = prime_flags(a+step*rows)
        target = prime_flags(b+step*rows)
        # Match random picks within the same diagonal, sign and 256-row block.
        counts = [np.bincount(group//BLOCK, minlength=size//BLOCK)
                  for group in (rows, rows[source], rows[target], rows[source & target])]
        score.add(*counts)
    print("Pairs outside the grid", size*len(offsets))
    score.report("Diagonal after screening")
    assert score.hits == 114_289 and score.eligible == 494_874


# Freeze the lookup from grid_affine_predict.experiment before labeling any test group.
Q, M, PERIOD = 524_287, 256, 385
STEP = 3*M*Q
OFFSET = 1+M*Q*pow(M*Q, -1, 3)
K = ((1 << 50)+STEP-1)//STEP
INDICES = [i for i in range(1, 9) if gcd(OFFSET+STEP*(K+i), PERIOD) == 1]
assert INDICES == [1, 2, 4, 5, 6, 7]


def labels(u, v, bits):
    x = 1 << (bits-1)
    lower = (x+STEP-1)//STEP
    a = K+PERIOD*u
    b = 1+PERIOD*v
    assert lower <= a.min() <= a.max() < 2*lower and 1 <= b.min() <= b.max() <= lower//32
    values = np.stack([OFFSET+STEP*(a+i*b) for i in INDICES])
    assert x < values.min() <= values.max() < 2*x < 3*x < Q**3
    return values


def learn():
    u, v = np.indices((256, 128))
    values = labels(u, v, 51)
    unique, loc = np.unique(values.ravel(), return_inverse=True)
    known = prime_flags(unique)[loc].reshape(values.shape)
    assert len(unique) == 4711 and known.sum() == 25882
    print("Training appearances, distinct integers, prime appearances", values.size, len(unique), known.sum())
    rules = []
    for bits in range(8):
        width = 1 << bits
        groups = known.reshape(6, 256, 128//width, width)
        choice = groups.sum(axis=2).argmax(axis=0)
        rules.append(choice[:, np.arange(128) % width])
    rules = np.stack(rules)
    hits = known[rules, u, v].sum(axis=(1, 2))
    assert hits.tolist() == [5571, 6083, 6853, 7828, 9431, 11512, 14730, 18630]
    print("Training hits by stride bits", hits, "out of", u.size)
    return rules, unique


def score(rules, u, v, values, train):
    """Use only the low eight row bits and the chosen number of stride bits."""
    assert np.unique(values).size == values.size
    assert not np.intersect1d(values, train).size
    picks = rules[:, u % 256, v % 128]
    actual = prime_flags(values)
    rates = actual.mean(axis=0)
    expected = rates.sum()
    sd = sqrt(np.sum(rates*(1-rates)))
    hits = actual[picks, np.arange(u.size)].sum(axis=1)
    print("Bits, distinct integers, primes, choices", int(values.min()).bit_length(),
          values.size, actual.sum(), u.size)
    print("Independent uniform picks per group, mean hits, SD, rate", expected, sd, rates.mean())
    print("Bits, hits, rate, ratio, difference in reference SDs")
    for bits, count in enumerate(hits):
        print(bits, count, round(count/u.size, 7), round(count/expected, 6), round((count-expected)/sd, 4))


def main():
    started = process_time()
    projection()
    diagonal_check()
    rules, train = learn()
    # Keep all six alternatives disjoint. For each i, u+i*v increases
    # strictly. Different i give distinct residues modulo 385.
    u = np.arange(1280, 6144)
    v = (u-1280)//38
    score(rules, u, v, labels(u, v, 51), train)
    # Six complete copies of all 256*128 keys. A gap of 1024 between
    # copies exceeds the largest extra offset 7*127 from the stride.
    block, v, row = np.indices((6, 128, 256)).reshape(3, -1)
    u = 230400+33792*block+256*v+row
    assert np.array_equal(u % 256, row)
    score(rules, u, v, labels(u, v, 56), train)
    print("CPU seconds", round(process_time()-started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    main()
