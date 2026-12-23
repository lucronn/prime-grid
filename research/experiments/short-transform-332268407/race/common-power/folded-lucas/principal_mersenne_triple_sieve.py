"""Cross two representation sieves and verify every surviving q=24p+1 decision."""

from hashlib import sha256
from math import isqrt
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_runs import quarter_bit
from principal_triangular_rotations import (
    ADDITIONS, FINAL, FIRST, STOP, decisions, previous, prime_table, remove_verified,
)

LOWER = 24*FIRST+1
UPPER = 24*STOP+1
STEP = 48
SIZE = (UPPER-LOWER)//STEP+1
EXCLUDED = "91b3e1fdf96da5e91a99f13b8b8b395873adc3722d32de236894ba8d36b1e857"
SURVIVORS = "8602bb2d4940d790482175e26c76102db81f51ebeca3fbfab6305bd14b794ead"


def inputs():
    prior = previous()
    hits = np.array(sorted(decisions()), dtype="<u4")
    positions = np.searchsorted(prior, hits)
    additions = hits[prior[positions.clip(max=len(prior)-1)] == hits]
    assert sha256(additions).hexdigest() == ADDITIONS
    current = remove_verified(prior, additions)
    assert len(current) == 7_499_997 and sha256(current).hexdigest() == FINAL
    return current


def prime_partners(prior):
    assert LOWER % STEP == 25 and np.all(prior % 2)
    prime = np.ones(SIZE, dtype=np.bool_)
    for r in prime_table(isqrt(UPPER)):
        if STEP % r:
            prime[-LOWER*pow(STEP, -1, r) % r::r] = False
    return prior[prime[(prior-FIRST)//2]]


def represent(coefficient, positions):
    """Mark x^2 + coefficient*y^2 in the progression without per-q powering."""
    flags = np.zeros(SIZE, dtype=np.bool_)
    squares = np.arange(1, isqrt(UPPER)+1, 2, dtype=np.int64)**2
    groups = {}
    # In the octic test the second coordinate must be odd.
    start, stride = (1, 2) if coefficient == 64 else (4, 4)
    for y in range(start, isqrt(UPPER//coefficient)+1, stride):
        term = coefficient*y*y
        residue = (LOWER-term) % STEP
        if residue not in groups:
            groups[residue] = squares[squares % STEP == residue]
        values = groups[residue]
        if len(values):
            left, right = np.searchsorted(values, [LOWER-term, UPPER-term+1])
            flags[(values[left:right]+term-LOWER)//STEP] = True
    return flags[positions]


def sieve(prior):
    started = process_time()
    pairs = prime_partners(prior)
    positions = (pairs-FIRST)//2
    sieved = process_time()
    cubic = represent(27, positions)
    octic = represent(64, positions)
    hits = pairs[cubic & octic]
    classified = process_time()
    direct = np.fromiter((pow(fmpz(2), p, 24*p+1) == 1 for p in map(int, pairs)),
                         dtype=np.bool_, count=len(pairs))
    assert np.array_equal(pairs[direct], hits)
    assert (len(pairs), cubic.sum(), octic.sum(), len(hits)) == (868980, 290277, 217390, 72390)
    tested = process_time()
    print("pairs, cubic, octic, joint", len(pairs), cubic.sum(), octic.sum(), len(hits))
    print("CPU seconds for sieve, forms, powering", round(sieved-started, 4),
          round(classified-sieved, 4), round(tested-classified, 4))
    return hits


def main():
    prior = inputs()
    hits = sieve(prior)
    for p in map(int, hits):
        q = 24*p+1
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        residue = pow(2, p, q*q)
        assert residue % q == 1 and residue != 1
        assert q % 16 == 9 and quarter_bit(q, 2) == 1 and quarter_bit(q, 3) == 0
        v = pow(2, (p+1)//2, q)+1
        assert pow(v, (q-1)//2, q) == q-1
    remaining = remove_verified(prior, hits)
    assert int(hits.sum())+int(remaining.sum()) == int(prior.sum())
    assert sha256(hits).hexdigest() == EXCLUDED
    assert len(remaining) == 7_427_607 and int(remaining.sum()) == 3_101_282_602_778_797
    assert sha256(remaining).hexdigest() == SURVIVORS
    print("first three p", hits[:3])
    print("verified exclusions", len(hits), sha256(hits).hexdigest())
    print("remaining, sum and digest", len(remaining), int(remaining.sum()),
          sha256(remaining).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
