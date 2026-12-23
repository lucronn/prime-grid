"""Sieve 1+76831*(s*2^u)^2 and price direct Proth tests on the survivors."""
from argparse import ArgumentParser
from hashlib import sha256
from math import ceil, expm1, exp, log, log2
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from grid_census import YEAR, checked_ms
from grid_heritage_classmask import A, D
from grid_strip_holdout import small_primes

U = 166_096_397
SIZE = 3 << 26
BITS = 22
TRIAL = 1 << BITS
CHUNK = 1 << 19
SURVIVORS = 10_173_575
DIGEST = "e99ef22dd1e31ebfa3e1a1b692c4ef0a44b63cf6933d0bbf58cd5dba7b12ff61"


def bounds():
    assert D % 24 == 7 and fmpz(D).is_prime()
    assert A % 8 == 1
    for s in (1, 3*SIZE-2):
        k = D*s*s
        assert k < 1 << 75
        bits = 2*U+arb(k).log()/arb(2).log()
        digits = (2*U*arb(2).log()+arb(k).log())/arb(10).log()
        print("s, multiplier, log2(n-1), log10(n-1)", s, k, bits.str(18), digits.str(18))
        assert 332_192_810 < bits and bits < 332_192_870
        assert 99_999_999 < digits and digits < 100_000_019
    print("Proth years per longest power", (2*U+73)*checked_ms()["checked_ms"]/1000/YEAR)


def small_checks():
    primes = trials = 0
    for u in (17, 29, 59):
        for t in range(512):
            s = 1+3*t
            k = D*s*s
            if k >= 1 << (2*u):
                continue
            n = 1+(k << (2*u))
            prime = fmpz(n).is_prime()
            assert n % 12 == 5
            assert prime == (pow(3, (n-1)//2, n) == n-1)
            if prime:
                assert g.powmod(3, k << (2*u-1), n) == n-1
            primes += int(prime)
            trials += 1
    print("Small Proth checks, primes", trials, primes)


def offsets(p):
    """Both roots in t when −D is a square, for split odd p."""
    r = int(fmpz(-D).sqrtmod(p))
    assert (r*r+D) % p == 0
    value = pow(r*pow(2, U, p), -1, p)
    inverse = pow(3, -1, p)
    return (value-1)*inverse % p, (-value-1)*inverse % p


def sieve(verify=False):
    live = np.ones(SIZE, dtype=bool)
    count = split = 0
    for p in small_primes(TRIAL):
        count += 1
        if verify:
            assert fmpz(p).is_prime()
        if p < 5 or g.legendre(-D, p) != 1:
            continue
        split += 1
        a, b = offsets(p)
        assert a != b
        for i in (a, b):
            assert (1+D*(1+3*i)**2*pow(4, U, p)) % p == 0
            if verify:
                for j in (i, i+((SIZE-1-i)//p)*p):
                    s = 1+3*j
                    assert D*s*s*g.powmod(2, 2*U, p) % p == p-1
            live[i::p] = False
    if verify:
        assert count == 1+sum(int(fmpz(p).is_prime()) for p in range(3, TRIAL, 2))
        # Recheck each sample by direct substitution with every trial prime.
        # Reducing before multiplying keeps both arrays within signed int64.
        primes = np.fromiter(small_primes(TRIAL), dtype=np.int64)
        factors = np.fromiter((D*pow(2, 2*U, int(p)) % int(p) for p in primes), dtype=np.int64)
        for center in (0, SIZE//2, SIZE-128):
            for i in range(center, center+128):
                square = (1+3*i)**2
                assert live[i] == bool(((1+(square % primes)*factors) % primes).all())
    assert (count, 2*split, int(live.sum())) == (295_947, 295_930, SURVIVORS)
    assert sha256(np.packbits(live, bitorder="little")).hexdigest() == DIGEST
    print("Primes, split progressions, remaining", count, 2*split, int(live.sum()))
    print("Packed survivor digest", DIGEST)
    return live


def schedule(live):
    elapsed = checked_ms()["checked_ms"]/1000
    scale = BITS*exp(float(arb.const_euler()))
    total = steps = 0
    mean = hazard = 0.0
    crossed = False
    for start in range(0, len(live), CHUNK):
        t = start+np.flatnonzero(live[start:start+CHUNK])
        s = 1+3*t
        logs = log2(D) + 2*np.log2(s)
        lengths = np.floor(logs).astype(np.int64)
        # Correct any possible near-integer logarithms by integer bit lengths.
        for i in np.flatnonzero(np.abs(logs-np.rint(logs)) < 1e-10):
            lengths[i] = (D*int(s[i])**2).bit_length()-1
        updates = 2*U-1+lengths
        probs = scale/(2*U+logs)
        exposure = -np.log1p(-probs)
        if not crossed and hazard+exposure.sum() >= log(2):
            stop = int(np.searchsorted(hazard+exposure.cumsum(), log(2)))+1
            work = steps+int(updates[:stop].sum())
            assert (total+stop, int(t[stop-1]), work) == (5_876_402, 116_282_007, 1_952_098_802_014_235)
            print("50% tests, last t, steps, T4 years",
                  total+stop, int(t[stop-1]), work, work*elapsed/YEAR)
            crossed = True
        steps += int(updates.sum())
        total += len(t)
        mean += float(probs.sum())
        hazard += float(exposure.sum())
    assert crossed and total == int(live.sum())
    assert mean <= 1.20002 and -expm1(-hazard) >= 0.69881
    print("Full cost, mean, exposure, chance", steps*elapsed/YEAR, mean, hazard, -expm1(-hazard))
    proof = ceil((2*U+73)*elapsed)
    print("Long proof seconds, selection seconds per survivor", proof, (YEAR-1000-2*proof)/total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    bounds()
    small_checks()
    live = sieve(parser.parse_args().verify)
    schedule(live)
    print("Single-thread CPU seconds", process_time()-start)
