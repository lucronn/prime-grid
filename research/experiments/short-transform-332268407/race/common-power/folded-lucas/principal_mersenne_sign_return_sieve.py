"""Check the first length-16 signed frequency at q=32p+1 in the current Mersenne list."""

from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import fmpz

from principal_mersenne_power_sign_sieve import (
    FIRST, NEW_HITS, STOP, SURVIVORS, direct, inputs, prime_table, progression, remove_verified,
    trace_check,
)

START = FIRST+(5-FIRST) % 6
LOW = 32*START+1
HIGH = 32*STOP+1
SIZE = (STOP-START)//6+1
STRIDE = 192
EXCLUDED = "972ef0f478c7c1a3b79a8a26103cf390ab314aeb9c2acf632c8e12cd6f202e31"
REMAINING = "a9f8ee5e4efc382eb72798016d58555bb5efc233c7efb2f952a3dd8453f32988"


def prior():
    old = inputs()
    pairs = progression(old)
    hits = pairs[direct(pairs, 30)]
    assert sha256(hits).hexdigest() == NEW_HITS
    result = remove_verified(old, hits)
    assert sha256(result).hexdigest() == SURVIVORS
    return result


def eligible(previous):
    assert LOW % STRIDE == 161
    possible = previous[previous % 6 == 5]
    flags = np.ones(SIZE, dtype=np.bool_)
    for r in prime_table(isqrt(HIGH)):
        if STRIDE % r:
            flags[-LOW*pow(STRIDE, -1, r) % r::r] = False
    selected = flags[(possible-START)//6]
    check = np.fromiter((fmpz(32*p+1).is_prime() for p in map(int, possible)),
                        dtype=np.bool_, count=len(possible))
    assert np.array_equal(selected, check)
    return possible[selected]


def form_parity(coefficient, positions):
    """Return 1 for an even second coordinate, 2 for odd, 0 for no representation."""
    squares = np.arange(1, isqrt(HIGH)+1, 2, dtype=np.int64)**2
    table = np.zeros(SIZE, dtype=np.uint8)
    cache = {}
    for b in range(1, isqrt(HIGH//coefficient)+1):
        shift = coefficient*b*b
        role = (LOW-shift) % STRIDE
        if role not in cache:
            cache[role] = squares[squares % STRIDE == role]
        values = cache[role]
        if not len(values):
            continue
        first, stop = np.searchsorted(values, (LOW-shift, HIGH-shift+1))
        offsets = (values[first:stop]+shift-LOW)//STRIDE
        table[offsets] |= 1 << (b % 2)
    result = table[positions]
    assert np.all(result < 3)
    return result


def screen(previous):
    start = process_time()
    pairs = eligible(previous)
    sieved = process_time()
    positions = (pairs-START)//6
    first = form_parity(256, positions)
    second = form_parity(32, positions)
    predicted = (first != 0) & (first == second)
    represented = process_time()
    # The two-form rule is checked as a possible prefilter over this finite list.
    signs = np.fromiter((pow(fmpz(2), p, 32*p+1) for p in map(int, pairs)),
                        dtype=np.uint64, count=len(pairs))
    powered = process_time()
    opposite = signs == 32*pairs.astype(np.uint64)
    positive = signs == 1
    misses = int(np.count_nonzero(predicted != (positive | opposite)))
    assert (len(pairs), int(predicted.sum()), misses) == (399_730, 50_040, 0)
    assert int(positive.sum()) == 25_026 and int(opposite.sum()) == 25_014
    print("prime pairs, two-form matches, exceptions, +1, -1",
          len(pairs), int(predicted.sum()), misses, int(positive.sum()), int(opposite.sum()))
    print("sieve with checks, two forms, direct powers CPU seconds",
          *(round(d, 5) for d in (sieved-start, represented-sieved, powered-represented)))
    return pairs[positive]


def verify(p):
    q = 32*p+1
    assert fmpz(p).is_prime() and fmpz(q).is_prime() and trace_check(p, q)
    quotient, remainder = divmod(pow(2, p, q*q)-1, q)
    assert not remainder and quotient
    # U=1+c M/q gives −3 at q and 1 on every other component.
    c = -4*pow(quotient, -1, q) % q
    assert (1+c*quotient) % q == q-3
    assert q % 3 == 2 and fmpz(-3).jacobi(q) == -1
    step = pow(-3, p, q)
    assert pow(step, 16, q) == q-1
    return c, step


def main():
    previous = prior()
    hits = screen(previous)
    start = process_time()
    for p in map(int, hits):
        c, step = verify(p)
        if p == int(hits[0]):
            print("first p, q, c, step", p, 32*p+1, c, step)
    print("independent power, trace and character checks CPU seconds", round(process_time()-start, 5))
    current = remove_verified(previous, hits)
    assert len(hits) == 25_026 and sha256(hits).hexdigest() == EXCLUDED
    assert len(current) == 7_347_215 and int(current.sum()) == 3_067_730_625_275_863
    assert sha256(current).hexdigest() == REMAINING
    assert int(current.sum())+int(hits.sum()) == int(previous.sum())
    print("first three", hits[:3])
    print("new exclusions", len(hits), sha256(hits).hexdigest())
    print("remaining, sum, hash", len(current), int(current.sum()), sha256(current).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
