"""Identify large positive quarter-score contributions on the current exponent list."""

from hashlib import sha256
from math import isqrt
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_triple_sieve import (
    EXCLUDED, FIRST, STOP, SURVIVORS, inputs, prime_table, remove_verified, sieve,
)
from principal_mersenne_words import trace_check

NEW = "677a985fa28ad3f6e5b783faf82f5986c5ae4c5a32b8836800a4d23cb78585b7"
CURRENT = "52ea05b4d842867a3778f1c58fef5dc1897cff2af21a9207c0c1b61c0bb12282"


def prior_exponents():
    old = inputs()
    hits = sieve(old)
    assert sha256(hits).hexdigest() == EXCLUDED
    result = remove_verified(old, hits)
    assert sha256(result).hexdigest() == SURVIVORS
    return result


def partners(prior):
    start = FIRST+(11-FIRST) % 12
    origin = 26*start+1
    step = 26*12
    assert origin % 8 == 7 and origin % 3 == 2
    valid = np.ones((STOP-start)//12+1, dtype=np.bool_)
    for ell in prime_table(isqrt(26*STOP+1)):
        if step % ell:
            valid[-origin*pow(step, -1, ell) % ell::ell] = False
    possible = prior[prior % 12 == 11]
    return possible[valid[(possible-start)//12]]


def main():
    prior = prior_exponents()
    started = process_time()
    pairs = partners(prior)
    sieved = process_time()
    matches = np.fromiter((pow(fmpz(2), p, 26*p+1) == 1 for p in map(int, pairs)),
                          dtype=np.bool_, count=len(pairs))
    hits = pairs[matches]
    powered = process_time()
    assert 26*STOP+1 < 1 << 34
    for p in map(int, hits):
        q = 26*p+1
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and q % 8 == 7
        assert trace_check(p, q)
        y = pow(2, p, q*q)
        assert y % q == 1 and y != 1
        # The complementary divisor M/q is 1 mod 8 and 2 mod 3.
        assert (pow(2, p, 24)-1)*pow(q, -1, 24) % 24 == 17
    current = remove_verified(prior, hits)
    assert int(current.sum())+int(hits.sum()) == int(prior.sum())
    assert len(pairs) == 219_592 and len(hits) == 16_944 and sha256(hits).hexdigest() == NEW
    assert len(current) == 7_410_663 and int(current.sum()) == 3_094_211_061_136_141
    assert sha256(current).hexdigest() == CURRENT
    print("eligible pairs, first three hits", len(pairs), hits[:3])
    print("new hits", len(hits), sha256(hits).hexdigest())
    print("remaining, sum and hash", len(current), int(current.sum()), sha256(current).hexdigest())
    print("new sieve, direct, verification CPU s", round(sieved-started, 4),
          round(powered-sieved, 4), round(process_time()-powered, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
