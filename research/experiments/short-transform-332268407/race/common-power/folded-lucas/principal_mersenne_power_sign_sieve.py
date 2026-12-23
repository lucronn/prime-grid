"""Evaluate the lifted parity at prize size with q=30p+1 known, and audit that screen."""

from collections import Counter
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import fmpz

from principal_mersenne_quarter_sieve import (
    CURRENT, FIRST, NEW, STOP, partners, prime_table, prior_exponents, remove_verified,
)
from principal_mersenne_words import trace_check
from principal_mersenne_power_sign import orbit_score

SMALL = prime_table(251)[1:]
NEW_HITS = "58cfad7eeada409ff38059b0b530a4c6d0638e9c969a4a36fe6e06d1486c7ffc"
SURVIVORS = "4a2e5b56ab53e8b2fde18eff32d335219576f693ef17004e011c6509dafcabdb"


def direct(pairs, step):
    return np.fromiter((pow(fmpz(2), p, step*p+1) == 1 for p in map(int, pairs)),
                       dtype=np.bool_, count=len(pairs))


def inputs():
    prior = prior_exponents()
    pairs = partners(prior)
    hits = pairs[direct(pairs, 26)]
    assert sha256(hits).hexdigest() == NEW
    previous = remove_verified(prior, hits)
    assert sha256(previous).hexdigest() == CURRENT
    return previous


def progression(previous):
    # A divisor q must be 7 mod 8 here, which forces p = 1 mod 4.
    start = FIRST+(1-FIRST) % 4
    first = 30*start+1
    assert first % 120 == 31
    good = np.ones((STOP-start)//4+1, dtype=np.bool_)
    for r in prime_table(isqrt(30*STOP+1)):
        if 120 % r:
            good[-first*pow(120, -1, r) % r::r] = False
    candidates = previous[previous % 4 == 1]
    selected = good[(candidates-start)//4]
    # Cross-check the complete flag vector against primality, including every miss.
    exact = np.fromiter((fmpz(30*p+1).is_prime() for p in map(int, candidates)),
                        dtype=np.bool_, count=len(candidates))
    assert np.array_equal(exact, selected)
    return candidates[selected]


def symbols(p, q):
    """Find a small V with Jacobi +1 at M and Legendre −1 at q."""
    for ell in SMALL:
        residue = (pow(2, p, ell)-1) % ell
        if not residue:
            continue
        # Both odd denominators are 3 mod 4, so the reciprocity sign is common.
        if fmpz(residue).jacobi(ell) != fmpz(q).jacobi(ell):
            v = ell if fmpz(ell).jacobi(q) < 0 else -ell
            assert fmpz(v).jacobi(q) == -1
            assert fmpz(residue).jacobi(ell)*(-1)**((ell-1)//2)*(1 if v > 0 else -1) == 1
            return v
    raise AssertionError("Small multiplier list exhausted")


def generator(p, q, width):
    tests = [width//r for r in prime_table(width) if width % r == 0]
    for a in range(2, q):
        h = pow(a, 2*p, q)
        if h and all(pow(h, k, q) != 1 for k in tests):
            assert pow(h, width, q) == 1
            return h
    raise AssertionError("Missing subgroup generator")


def local_parity(p, q, v, inverse):
    """Compute the actual sign changes on the one surviving component."""
    width = (q-1)//(2*p)
    h = generator(p, q, width)
    multiplier = pow(v, p, q)
    y = inverse
    flips = 0
    for _ in range(width):
        flips += (2*y > q) != (2*(y*multiplier % q) > q)
        y = y*h % q
    assert y == inverse
    return flips


def verify(p, q):
    assert fmpz(p).is_prime() and fmpz(q).is_prime() and q % 8 == 7
    assert trace_check(p, q)
    quotient, residue = divmod(pow(2, p, q*q)-1, q)
    assert residue == 0 and quotient
    inverse = pow(quotient, -1, q)
    # Implicit U=1+c(M/q) is −1 at q and +1 on every other component.
    c = -2*inverse % q
    assert (1+c*quotient) % q == q-1
    return inverse, c


def small_checks():
    for p, q in ((11, 23), (23, 47)):
        m = (1 << p)-1
        inverse, c = verify(p, q)
        u = 1+c*(m//q)
        assert fmpz(u).jacobi(m) == -1
        for v in (3, 5, 7, 11, 13, 17, 19):
            assert local_parity(p, q, v, inverse) % 2 == int(fmpz(v).jacobi(q) < 0)
        v = symbols(p, q)
        assert fmpz(v).jacobi(m) == 1
        count, output = orbit_score(p, [(u, v)])
        assert output == [1]
        print("small p, q, U, V, full orbit count", p, q, u, v, count)


def main():
    small_checks()
    previous = inputs()
    start = process_time()
    pairs = progression(previous)
    sieved = process_time()
    hits = pairs[direct(pairs, 30)]
    powered = process_time()
    controls = [verify(p, 30*p+1) for p in map(int, hits)]
    verified = process_time()
    flips, multipliers = Counter(), Counter()
    for p, (inverse, c) in zip(map(int, hits), controls):
        q = 30*p+1
        v = symbols(p, q)
        count = local_parity(p, q, v, inverse)
        assert count % 2 == 1
        flips[count] += 1
        multipliers[v] += 1
        if p == int(hits[0]):
            print("first p, q, c, V, flips", p, q, c, v, count)
    folded = process_time()
    current = remove_verified(previous, hits)
    assert len(pairs) == 575_619 and len(hits) == 38_422
    assert sha256(hits).hexdigest() == NEW_HITS
    assert len(current) == 7_372_241 and int(current.sum()) == 3_078_183_512_357_539
    assert sha256(current).hexdigest() == SURVIVORS
    assert max(map(abs, multipliers)) == 67
    assert int(current.sum())+int(hits.sum()) == int(previous.sum())
    print("pairs, first p", len(pairs), hits[:3])
    print("hits", len(hits), sha256(hits).hexdigest())
    print("current, sum, hash", len(current), int(current.sum()), sha256(current).hexdigest())
    print("flip counts", sorted(flips.items()))
    print("small multiplier counts", sorted(multipliers.items(), key=lambda kv: abs(kv[0])))
    print("sieve, power, independent verification, 15 terms CPU seconds",
          *(round(x, 4) for x in (sieved-start, powered-sieved, verified-powered, folded-verified)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
