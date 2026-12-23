"""Apply quadratic grid tracks to the previously screened 100-million-digit Proth labels."""
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from math import prod

import numpy as np
from flint import ctx

from grid_quadratic_paths import BOUND, CUTOFF, DEEP, PRIMES, SIZE, ranked_paths
from grid_straight_transfer import MASK_HASH, STOP, remaining_mask
from grid_strip_holdout import Score
from proth_eta import COUNT, EXPONENT

WIDTH = 8192
START = WIDTH // 2
MODULI = [p for p in PRIMES if 3 < p <= DEEP]


def root(p):
    """The one t mod p for which N_t = 1 + (2+3t) 2^E vanishes."""
    r = (-pow(2, -EXPONENT, p)-2)*pow(3, -1, p) % p
    assert (1+(2+3*r)*pow(2, EXPONENT, p)) % p == 0
    return r


def rank():
    constants = np.arange(WIDTH)
    scores = np.ones(WIDTH, dtype=object)
    weights = []
    for p in MODULI:
        if p <= CUTOFF:
            continue
        targets = (root(p)-constants) % p
        j = np.arange(p)
        multiplicities = np.bincount(j*(j+1) % p, minlength=p)
        scores *= p-multiplicities[targets]
        weights.append((p, root(p)))
    order = np.argsort(scores, kind="stable")
    top = order[-SIZE:]
    for c in top:
        # Independent root counts from the discriminant.
        def weight(p, r):
            value = pow(1+4*(r-int(c)), (p-1)//2, p)
            return p if value == p-1 else p-1-value

        assert prod(weight(p, r) for p, r in weights) == scores[c]
    print("Top constants", top[:-9:-1])
    print("Mean adjusted weight", np.mean(scores[top]/prod(p-1 for p, r in weights)))
    return order


def screens():
    sieve = np.ones(COUNT, np.bool_)
    for p in MODULI:
        sieve[root(p)::p] = False
        if p == CUTOFF:
            shallow = sieve.copy()
    return shallow, sieve


def trend(order, deep, survivors, rows):
    """Compare the whole ranking with deep survival, conditional on the exact s."""
    ranks = np.empty(WIDTH, dtype=float)
    ranks[order] = np.linspace(-1, 1, WIDTH)
    delta, variance = 0., 0.
    bins, hits = np.zeros(8, int), np.zeros(8, int)
    for s in rows:
        start = s*(s+1)
        eligible = deep[start:start+WIDTH]
        outcome = survivors[start:start+WIDTH]
        n, total = int(eligible.sum()), int(outcome.sum())
        weights = ranks[eligible]
        delta += ranks @ outcome-total*weights.mean()
        variance += weights.var()*total*(n-total)/(n-1)
        bins += eligible[order].reshape(8, -1).sum(axis=1)
        hits += outcome[order].reshape(8, -1).sum(axis=1, dtype=np.int64)
    print("Final retention by octile, bottom to top", np.round(hits/bins, 6))
    print("Linear rank score excess, reference SD, z", delta, variance**.5, delta/variance**.5)


def test():
    assert COUNT == WIDTH**2 and STOP == BOUND
    order = rank()
    top = order[-SIZE:]
    # Carry over the best visible constants that fit the narrower domain.
    original, _ = ranked_paths()
    naive = original[-1][original[-1] < WIDTH]
    print("Naive track count", len(naive), "shared with adjusted", len(set(top) & set(naive)))
    with redirect_stdout(StringIO()):
        mask = remaining_mask()
    assert sha256(mask).hexdigest() == MASK_HASH
    survivors = np.unpackbits(np.frombuffer(mask, np.uint8), bitorder="little")
    shallow, deep = screens()
    assert not np.any(survivors & ~deep)
    assert 2*START+2 > WIDTH and (WIDTH-1)*WIDTH+WIDTH == COUNT
    # Each individual step s is its own matched stratum, with 8,192 constants.
    tests = {"251 to 4096": (shallow, deep), "251 to end": (shallow, survivors),
             "4096 to end": (deep, survivors)}
    holdout = range(2048, START, 2)
    main = range(START, WIDTH)
    assert 4*holdout.start+6 > WIDTH
    assert holdout[-1]*(holdout[-1]+1)+WIDTH <= START*(START+1)
    for rows in (main, holdout):
        trend(order, deep, survivors, rows)
    for name, chosen, rows in (("original", naive, main), ("adjusted", top, main),
                               ("fresh", top, holdout)):
        for label, (eligible, result) in tests.items():
            score = Score()
            for i in range(0, len(rows), 256):
                steps = np.array(rows[i:i+256], dtype=np.int32)
                ids = (steps*(steps+1))[:, None]+np.arange(WIDTH, dtype=np.int32)
                good, hit = eligible[ids], result[ids]
                score.add(good.sum(axis=1), good[:, chosen].sum(axis=1),
                          hit.sum(axis=1), hit[:, chosen].sum(axis=1))
            score.report(name+" "+label)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for the replay")
    ctx.threads = 1
    test()
