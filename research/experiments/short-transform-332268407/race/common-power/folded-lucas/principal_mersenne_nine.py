"""Evaluate fixed quadratic and sixth-power predictions at q=18p+1."""

from hashlib import sha256
from math import isqrt, log, sqrt
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_archives import archive_hits
from principal_mersenne_words import (
    FIRST, STOP, POSITIVE, SIGNED, compare, factor_sweep, seven, sparse, survivor_blocks,
    trace_check,
)
from principal_window import prime_table
from proth_recent_research import BOUNDARY

OLD = "486c492dabbc6518ddd2cad41c9c14b933511f6a429d050b1ef446c6a5b1454a"
PREDICTIONS = "fb21156cc829b88d98db518687b5b4a7850c8be82dfae4d147644290879230d6"
AFTER_ARCHIVES = "6b0f0c581d973795c4235bf9672e7882f533afa809b3ebc96cb4541b7b6bcdf7"
ADDITIONS = "0f317db937d288f23157eeb681ec840b9c6610eda115297124a552c2a38bc159"
REMAINING = "24bbcae43d903a74df847e247de5329464f846627ef8beb6ebdf0ae30ca0ad30"
START = FIRST+(3-FIRST) % 4
LOWER = 18*START+1
UPPER = 18*STOP+1
SIZE = (STOP-START)//4+1


def prime_pairs(start=START, stop=STOP):
    """Strike both progressions, using q=55 mod 72 to enforce quadratic reciprocity."""
    assert start % 4 == 3 and start > isqrt(18*stop+1)
    prime = np.ones((stop-start)//4+1, dtype=np.bool_)
    for r in prime_table(isqrt(18*stop+1)):
        if r > 2:
            prime[-start*pow(4, -1, r) % r::r] = False
        if r > 3:
            prime[-(18*start+1)*pow(72, -1, r) % r::r] = False
    return np.flatnonzero(prime)


def cubic_prediction(indices):
    """Gauss' cubic criterion reduces to y odd and x = 10,26 mod 36."""
    assert LOWER % 72 == 55
    residues = [i for i in range(36) if (i*i+27) % 72 == 55]
    assert residues == [10, 26]
    flags = np.zeros(SIZE, dtype=np.bool_)
    xs = np.sort(np.concatenate([np.arange(i, isqrt(UPPER)+1, 36, dtype=np.int64)**2
                                 for i in residues]))
    for y in range(1, isqrt(UPPER//27)+1, 2):
        offset = 27*y*y
        left, right = np.searchsorted(xs, [LOWER-offset, UPPER-offset+1])
        flags[(xs[left:right]+offset-LOWER)//72] = True
    return flags[indices]


def screen():
    began = process_time()
    indices = prime_pairs()
    p = START+4*indices
    split = cubic_prediction(indices)
    tau = np.fromiter((int(fmpz(t-1).divisor_sigma(0)) for t in map(int, p)),
                      dtype=np.int32, count=len(p))
    high = np.log(tau)/np.log(np.log(p)) >= BOUNDARY
    assert all((log(int(t))/log(log(int(k))) >= BOUNDARY) == flag
               for k, t, flag in zip(p[::101], tau[::101], high[::101]))
    predictions = sha256(np.column_stack((p, split, high)).astype("<u4").tobytes())
    assert predictions.hexdigest() == PREDICTIONS
    print("predictions p, sixth power flag, high score", predictions.hexdigest(), flush=True)
    predicted = process_time()

    # Solve only after the predictions have been computed.
    hit = np.fromiter((pow(fmpz(2), k, 18*k+1) == 1 for k in map(int, p)),
                      dtype=np.bool_, count=len(p))
    assert not np.any(hit & ~split)
    solved = process_time()
    direct = np.fromiter((pow(fmpz(2), 3*k, 18*k+1) == 1 for k in map(int, p)),
                         dtype=np.bool_, count=len(p))
    assert np.array_equal(direct, split)
    for k in map(int, p[hit]):
        q = 18*k+1
        assert fmpz(k).is_prime() and fmpz(q).is_prime()
        assert trace_check(k, q) and pow(2, k, q) == 1
    print("all pairs, sixth powers, hits", len(p), int(split.sum()), int(hit.sum()))
    print("predictions / all powers / controls CPU seconds",
          round(predicted-began, 4), round(solved-predicted, 4), round(process_time()-solved, 4))
    return p, split, high, hit


def prior_exponents():
    _, words, reports = compare([
        ("positive", sparse(POSITIVE, False)),
        ("signed", sparse(SIGNED, True)),
        ("b=7", seven()),
    ])
    words.update(factor_sweep(8, 1, 6))
    digest = sha256()
    sets = []
    for _, block in survivor_blocks(words, reports):
        packed = block.astype("<u4")
        digest.update(packed.tobytes())
        sets.append(packed)
    assert digest.hexdigest() == OLD
    return np.concatenate(sets)


def evaluate(p, split, high, hit):
    print("eligible pairs, higher scores, actual hits, higher hits, standardized difference")
    for label, group in (("all", np.ones_like(split)), ("sixth", split)):
        population = int(group.sum())
        selected = int((high & group).sum())
        matches = int((hit & group).sum())
        higher_hits = int((high & hit & group).sum())
        rate = matches/population
        variance = selected*rate*(1-rate)*(population-selected)/(population-1)
        z = (higher_hits-selected*rate)/sqrt(variance)
        print(label, population, selected, matches, higher_hits, round(z, 4))
    quadratic = (1-1.0/p)/9
    sixth = 3*quadratic*split
    for label, prediction in (("quadratic", quadratic), ("sixth", sixth)):
        print("forecast, hits, Brier", label, round(float(prediction.sum()), 3),
              int(hit.sum()), round(float(np.mean((hit-prediction)**2)), 8))


def remove_verified(exponents, matches):
    positions = np.searchsorted(exponents, matches)
    assert np.array_equal(exponents[positions], matches)
    return np.delete(exponents, positions)


def main():
    began = process_time()
    p, split, high, hit = screen()
    old = prior_exponents()
    archived = archive_hits()
    reused = np.array(sorted(archived), dtype="<u4")
    before = remove_verified(old, reused)
    assert sha256(before).hexdigest() == AFTER_ARCHIVES
    assert len(before) == 7_571_819 and before.sum() == 3_161_471_451_146_339
    print("archived, remaining, digest", len(reused), len(before), sha256(before).hexdigest())
    positions = np.searchsorted(before, p.astype("<u4"))
    selected = before[positions.clip(max=len(before)-1)] == p
    evaluate(p[selected], split[selected], high[selected], hit[selected])
    additions = p[selected & hit].astype("<u4")
    assert sha256(additions).hexdigest() == ADDITIONS
    remaining = remove_verified(before, additions)
    assert sha256(remaining).hexdigest() == REMAINING
    assert len(remaining)+len(additions) == len(before)
    assert int(remaining.sum())+int(additions.sum()) == int(before.sum())
    print("examples", [(k, 18*k+1) for k in map(int, additions[:3])])
    print("excluded and digest", len(additions), sha256(additions).hexdigest())
    print("remaining, bits and digest", len(remaining), int(remaining.sum()),
          sha256(remaining).hexdigest())
    print("CPU s", round(process_time()-began, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
