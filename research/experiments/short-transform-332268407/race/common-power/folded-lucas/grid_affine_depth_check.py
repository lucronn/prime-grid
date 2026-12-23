"""Check a scaled affine campaign and probe separated pieces of one full-size line."""
from hashlib import sha256
from math import comb, gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_affine_depth import M, N, RETRY_CUTOFF, SHRINK, W
from grid_circle_certified import verify
from grid_radial_walk import saved_step
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree


def strikes(first, step, primes):
    """Compute the forbidden index class at each prime. A common exclusion kills the line."""
    start = remainder_tree(primes, first)
    stride = remainder_tree(primes, step)
    result = []
    for p, a, b in zip(primes, start.tolist(), stride.tolist(), strict=True):
        if not b:
            if not a:
                return None
            continue
        result.append((p, -a*pow(b, -1, p) % p))
    return result


def segment(classes, start, length):
    if classes is None:
        return np.zeros(length, dtype=bool)
    keep = np.ones(length, dtype=bool)
    for p, offset in classes:
        keep[(offset-start) % p::p] = False
    return keep


def small_controls(factors, k, expected):
    # A smaller model uses the same n=1+qW(A+iB), with fewer screening primes.
    rng = Random(20261219)
    q = prod(factors)
    wheel = 30
    primes = list(small_primes(97))
    period = prod(primes)
    width, draws = 128, 14
    counts = []
    successes = checked = 0
    for _ in range(256):
        a = rng.randrange(k, 2*k)
        b = rng.randrange(1, k//(width*SHRINK)+1)
        first, step = 1+q*wheel*a, q*wheel*b
        labels = [first+i*step for i in range(width)]
        assert labels[-1] < q**3
        classes = strikes(fmpz(first), fmpz(step), primes)
        keep = np.concatenate([segment(classes, j, 32) for j in range(0, width, 32)])
        assert keep.tolist() == [gcd(n, period) == 1 for n in labels]
        truth = [bool(fmpz(n).is_prime()) for n in labels]
        assert all(ok or not prime for ok, prime in zip(keep, truth, strict=True))
        live = np.flatnonzero(keep).tolist()
        counts.append((sum(truth), len(live)))
        chosen = rng.sample(live, min(len(live), draws))
        for address in chosen:
            n = labels[address]
            valid = any(verify(n, factors, base) for base in (2, 3, 5, 7))
            assert valid == truth[address]
            checked += 1
            if valid:
                successes += 1
                break
    totals = (sum(s for _, s in counts), sum(p for p, _ in counts), successes, checked)
    assert totals == expected
    print("Scaled labels, survivors, primes, early stops, proof decisions", len(counts)*width, *totals)

    # Compare exact hypergeometric misses with the two moment inequalities.
    p1, s1 = np.mean(counts, axis=0)
    p2, s2 = np.mean(np.square(counts), axis=0)
    ratio = (p2/s2)**0.5
    cases = []
    for r in range(2, draws+1):
        miss = (1-ratio)**r
        if r*ratio >= 2*(1-ratio)*(1-miss):
            continue
        hits = [1-comb(s-p, min(r, s))/comb(s, min(r, s)) for p, s in counts]
        lower = p1**2*(1-miss)/p2
        a = s1-r+1
        upper = 1-(1-p1/a)**r*a**2/(s2-2*(r-1)*s1+(r-1)**2)
        observed = float(np.mean(hits))
        assert a > p1 and lower <= observed <= upper
        cases.append((r, lower, observed, upper))
    assert cases
    print("Moment controls, last case", len(cases), *cases[-1])


def full_line():
    # A deterministic timing input, kept separate from the fresh probability law.
    rng = Random(2310)
    q = saved_step()
    x = fmpz(1) << N
    scale = q*W
    k = (x+scale-1)//scale
    d = k//(M*SHRINK)
    common = fmpz.primorial_ui(RETRY_CUTOFF)
    for _ in range(10):
        a = k+fmpz(rng.randrange(int(k)))
        b = fmpz(rng.randrange(1, int(d)+1))
        first, step = 1+scale*a, scale*b
        if first.gcd(common).gcd(step) == 1:
            break
    else:
        raise AssertionError("Control draw ran out of attempts")
    assert x < first < first+(M-1)*step < 3*x
    return first, step


def full_controls():
    start = process_time()
    first, step = full_line()
    print("Line setup CPU seconds", round(process_time()-start, 3))
    limit = 1 << 20
    primes = list(small_primes(limit))
    product = fmpz.primorial_ui(limit)
    start = process_time()
    classes = strikes(first, step, primes)
    assert classes is not None
    print("Screen primes, forbidden progressions, projection seconds",
          len(primes), len(classes), round(process_time()-start, 3))
    size = 1 << 20
    digest = sha256()
    counts = []
    for start in (0, M//2, M-size):
        keep = segment(classes, start, size)
        digest.update(np.packbits(keep, bitorder="little").tobytes())
        counts.append(int(keep.sum()))
        for flag in (True, False):
            j = int(np.flatnonzero(keep == flag)[0])
            assert ((first+(start+j)*step).gcd(product) == 1) == flag
    assert counts == [248_543, 248_047, 248_510]
    assert digest.hexdigest() == "5463dc1583fa6c4ab4aae596a9a23e787f96d9f2d28f5e8b15b0ade6fe26d2ac"
    print("Prize-size segments, total, mask SHA256", counts, sum(counts), digest.hexdigest())

    # Measure a second block near the upper end of a 46-bit screen.
    limit = 1 << 46
    prime = fmpz(limit-2**21)
    high = []
    while len(high) < 32768:
        prime += 1
        if prime.is_prime():
            high.append(int(prime))
    assert high[-1] < limit
    start = process_time()
    rules = strikes(first, step, high)
    assert rules is not None
    hit = [(p, i) for p, i in rules if i < M]
    elapsed = process_time()-start
    assert len(hit) == 26 and all((first+i*step) % p == 0 for p, i in hit)
    print("High prime range, primes, matching positions, projection seconds",
          high[0], high[-1], len(high), len(hit), round(elapsed, 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    small_controls((101, 103, 107), 2**32, (15_245, 3234, 243, 1117))
    factors = (2**31-1, 2**61-1)
    scale = 30*prod(factors)
    small_controls(factors, (2**260+scale-1)//scale, (14_854, 726, 124, 2485))
    full_controls()
