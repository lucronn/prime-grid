"""Pooled prime selector on reduced grids and exact decoding at the target size."""
from itertools import combinations
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

import gmpy2 as g
import numpy as np
from flint import ctx, fmpz

from grid_heritage_adaptive import D, FIRST, STOP, W, complements
from grid_heritage_window import survivors

SINGLE = 16_787_807


def factors(x):
    result = [(int(p), e) for p, e in fmpz(x).factor()]
    assert prod(p**e for p, e in result) == x
    assert all(fmpz(p).is_prime() for p, _ in result)
    return result


def pooled(w, d, ts, seed):
    """Evaluate the shared power only for reduced instances."""
    assert w > max(ts)**4 and w % 2 == 0 and d >= 2 and d % 2 == 0
    assert len(set(ts)) == len(ts)
    labels = [1+g.mpz(w*t*t)**d for t in ts]
    modulus = g.lcm(*labels)
    common = g.lcm(*ts)
    exponent = (w*common**2)**d
    cuts = []
    for p, e in factors(w):
        extra = g.remove(common, p)[1]
        cuts.append(g.mpz(p)**(e*(d//2)+2*d*extra+1))
    prefix, remainder = divmod(exponent, prod(cuts))
    assert not remainder
    root = g.powmod(seed, prefix, modulus)
    leaves = list(complements(modulus, root, cuts))
    z = g.gcd(modulus, g.powmod(leaves[0], cuts[0], modulus)-1)
    mask = g.mpz(1)
    for value in leaves:
        mask = mask*(value-1) % z
    return z//g.gcd(mask, z)


def individual(w, d, ts, seed):
    """Use the same test with a separate exponent and modulus for each label."""
    parts = factors(w)
    selected = g.mpz(1)
    for t in ts:
        n = g.mpz(w*t*t)**d+1
        if g.powmod(seed, n-1, n) != 1:
            continue
        for p, e in parts:
            cut = g.mpz(p)**(g.remove(n-1, p)[1]-e*(d//2)+1)
            if g.gcd(g.powmod(seed, (n-1)//cut, n)-1, n) != 1:
                break
        else:
            selected *= n
    return selected


def decode_one(residue, d=D):
    """Recover a single selected multiplier from the product modulo SINGLE."""
    q = SINGLE
    assert q % 4 == 3 and fmpz(q).is_prime() and W % q
    assert 5*q < 2*FIRST and STOP-1 < 3*q
    exponent = pow(2*d, -1, (q-1)//2)
    y = pow((residue-1)*pow(W, -d, q), exponent, q)
    t = 2*q+max(y, q-y)
    if not FIRST <= t < STOP or (1+pow(W*t*t, d, q)) % q != residue:
        raise ValueError("Invalid one-label projection")
    return t


def projection():
    divisors = [1]
    for p, e in factors(2*D-4):
        divisors = [a*p**j for a in divisors for j in range(e+1)]
    primes = [d+1 for d in divisors if d+1 >= 311 and fmpz(d+1).is_prime() and W % (d+1)]
    modulus = prod(primes)
    assert len(primes) == 24 and modulus.bit_length() == 309
    a = pow(W, D, modulus)
    # Find k with a small, positive residue b of k*a.
    prev, b = modulus, a
    old, k = 0, 1
    maximum = (STOP-1)**4
    while b:
        if (k > 0 and gcd(k, b) == 1 and b > 2*maximum
                and 2*k*maximum+b*maximum**2 < modulus):
            return modulus, a, k, b
        quotient = prev//b
        prev, b = b, prev-quotient*b
        old, k = k, old-quotient*k
    raise ArithmeticError("No adequate multiplier")


def decode_two(residue, params):
    """The product is promised to have at most two marked labels."""
    modulus, a, k, b = params
    x = k*(residue-1)*pow(a, -1, modulus) % modulus
    total = x*pow(k, -1, b) % b
    product = (x-k*total)//b
    delta = total*total-4*product
    if product < 0 or delta < 0 or isqrt(delta)**2 != delta:
        raise ValueError("Invalid symmetric polynomials")
    result = []
    for sign in (-1, 1):
        value = (total+sign*isqrt(delta))//2
        if value == 0:
            continue
        t = isqrt(isqrt(value))
        if t**4 != value or t < FIRST or t >= STOP or t in result:
            raise ValueError("Invalid fourth power")
        result.append(t)
    if prod(1+a*t**4 for t in result) % modulus != residue:
        raise ValueError("Invalid product projection")
    return result


def check_readout():
    params = projection()
    m, a, k, b = params
    assert k*a % m == b
    print("Two-label modulus, multiplier, remainder", m, k, b)
    rng = np.random.default_rng(2310)
    samples = sorted(set([FIRST, STOP-1] + [
        FIRST+int(i) for i in rng.choice(np.flatnonzero(survivors()), 62, replace=False)]))
    assert decode_two(1, params) == []
    for t in samples:
        assert decode_one((1+pow(W*t*t, D, SINGLE)) % SINGLE) == t
    controls = 1
    for count in (1, 2):
        for ts in combinations(samples, count):
            value = prod(1+pow(W*t*t, D, m) for t in ts) % m
            assert decode_two(value, params) == list(ts)
            controls += 1
    print("Single projections and planted zero/one/two projections", len(samples), controls)


def reduced():
    cases = [(819_200_000, 2), (221_184_000, 4), (221_184_000, 8), (356_515_840, 2)]
    total = primes = collisions = recovered = 0
    for w, d in cases:
        for lo in range(1, 65, 8):
            ts = list(range(lo, lo+8))
            labels = [1+(w*t*t)**d for t in ts]
            actual = [n for n in labels if fmpz(n).is_prime()]
            target = prod(actual)
            total += len(ts)
            primes += len(actual)
            collisions += any(gcd(n, m) > 1 for n, m in combinations(labels, 2))
            assert pooled(w, d, ts, 1) == 1
            combined = 1
            for seed in (3, 5, 7, 11, 13):
                value = pooled(w, d, ts, seed)
                assert value == individual(w, d, ts, seed) and target % value == 0
                combined = g.lcm(combined, value)
                if seed == 3:
                    recovered += sum(value % n == 0 for n in actual)
            assert combined == target
    print("Labels, primes, batches with shared divisors, primes detected by three",
          total, primes, collisions, recovered)
    assert collisions > 0 and primes > 0

    # Same W and t range as at the target degree, with two known positive controls.
    ts = list(range(FIRST+28, FIRST+36))
    controls = [41_974_840, 41_974_842]
    product = prod(1+g.mpz(W*t*t)**8 for t in controls)
    for t in controls:
        product_of_one = int(pooled(W, 8, [t], 3) % SINGLE)
        assert decode_one(product_of_one, 8) == t
        assert product_of_one == (1+pow(W*t*t, 8, SINGLE)) % SINGLE
    # Equal projected inputs can give different projections of the final gcd.
    t = controls[0]
    n = 1+(W*t*t)**8
    other_seed = 1+n*(2*pow(n, -1, SINGLE) % SINGLE)
    assert other_seed % SINGLE == 3 and other_seed % n == 1
    assert pooled(W, 8, [t], 3) == n and n % SINGLE == 404_613
    assert pooled(W, 8, [t], other_seed) == 1
    assert pooled(W, 8, [t], n) == 1
    for t in set(ts)-set(controls):
        n = 1+(W*t*t)**8
        assert g.gcd(3, n) == 1 and g.powmod(3, n-1, n) != 1
    elapsed = {pooled: [], individual: []}
    for turn in range(6):
        for method in ((pooled, individual) if turn % 2 else (individual, pooled)):
            start = process_time()
            value = method(W, 8, ts, 3)
            elapsed[method].append(process_time()-start)
            assert value == product
    first, second = median(elapsed[pooled]), median(elapsed[individual])
    print("Degree 8, pooled and separate CPU s and ratio", first, second, first/second)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    reduced()
    check_readout()
