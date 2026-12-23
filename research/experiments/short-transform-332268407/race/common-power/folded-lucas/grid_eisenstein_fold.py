"""Locate at most two prime positions from a folded Eisenstein gcd."""
from collections import Counter
from itertools import combinations
from math import ceil, gcd, isqrt, lcm, log2, prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_eisenstein_monomial import B, M, four, parameters
from grid_eisenstein_slice import prime_range
from grid_eisenstein_word import multiply, norm, primary_gcd

R = 5_000_000_063
ODD = np.arange(1, isqrt(4*B**2//3)+1, 2, dtype=np.int64)


def square(t):
    return pow(t, (R-1)//2, R) == 1


def orient(a, b):
    return b if square(a*pow(b, -1, R)) else -b


def pack(u, v):
    """Identify a residue with its conjugate."""
    return u % R + R*min(v % R, (-v) % R)


def locate(t):
    """Lift a ratio modulo R, allowing either sign of the original b."""
    residues = ODD*t % R
    a_values = np.minimum(residues, R-residues)
    ok = (a_values < 2*B) & (a_values % 2 == 1)
    found = []
    for a, b in zip(a_values[ok].tolist(), ODD[ok].tolist()):
        d = (a*a+3*b*b)//4
        if d >= B**2 or gcd(a, b) != 1:
            continue
        factors = fmpz(d).factor()
        if len(factors) == 2 and all(q <= B and q % 3 == 1 and e == 1 for q, e in factors):
            found.append((a, b, d))
    return found[0] if len(found) == 1 else None


def decode(word, kappa):
    if not (0 <= word < R*((R+1)//2)):
        return None
    v, u = divmod(word, R)
    # Divide kappa-1 by D-kappa in the basis 1,h with h²=-3.
    x = u-kappa
    size = (x*x + 3*v*v) % R
    if not size:
        return None
    scale = (kappa-1)*pow(size, -1, R) % R
    real, imag = x*scale % R, -v*scale % R
    denominator = (1-kappa*real) % R
    if not denominator:
        return None
    product = 3*(real+1)*pow(denominator, -1, R) % R
    total = imag*(kappa*product+3) % R
    disc = (total*total-4*product) % R
    root = pow(disc, (R+1)//4, R)
    if root*root % R != disc:
        return None
    roots = [(total+sign*root)*pow(2, -1, R) % R for sign in (-1, 1)]
    if product and (not root or not square(product)):
        return None
    hits = [locate(t) for t in roots if t]
    if None in hits:
        return None
    return sorted(hits)


def measured(positions, A, m, factor):
    """Measure the gcd on reduced samples with actual primality outcomes."""
    z = 3**m*A*A*factor
    assert 3**m > 4*(A*A*factor)**2+1
    pi = (1, 0)
    expected = []
    for a, b, d in positions:
        assert A % a == A % d == 0
        n = 1+z*(z+1)*a*a//d
        assert (n-1) % factor == 0
        if fmpz(n).is_prime():
            expected.append((a,b,d))
        signed = orient(a,b)
        step = z//d*a
        oriented = (1+step*((a-signed)//2), -step*signed)
        assert norm(oriented) == n
        pi = multiply(pi, oriented)
    modulus = norm(pi)
    x = int(pow(fmpz(2), A*A*z*(z+1)//3, fmpz(modulus)))
    value = (x*x+x+1) % modulus
    real, imag = primary_gcd(pi, value)
    assert norm((real,imag)) == gcd(modulus, value)
    v = imag*pow(2, -1, R) % R
    word = pack(real-v, v)
    return word, sorted(expected)


def planted(positions, kappa):
    """Form the expected product modulo R directly from supplied winners."""
    u, v = 1, 0
    for a, b, d in positions:
        t = a*pow(orient(a, b), -1, R) % R
        inv = pow(t*t+3, -1, R)
        real = (kappa*t*t+3)*inv % R
        imag = (1-kappa)*t*inv % R
        u, v = (u*real-3*v*imag) % R, (u*imag+v*real) % R
    return pack(u,v)


def controls(use_extra):
    small = [q for q in prime_range(7, 43) if q % 3 == 1]
    counts = Counter()
    for r, s in combinations(small, 2):
        positions = four(r, s)
        A = lcm(*(a*d for a, _, d in positions))
        factor = 1
        if use_extra:
            factor = prod(q for q in prime_range(2*s+1, 2*s+36) if q % 3 == 1)
        first = ceil((2*log2(A*A*factor)+3)/log2(3))
        for m in range(first, first+24):
            z = 3**m*A*A*factor
            kappa = (2*z+1) % R
            if not square(kappa) or kappa in (1, R-1):
                continue
            word, expected = measured(positions, A, m, factor)
            assert word == planted(expected, kappa)
            if len(expected) <= 2:
                assert decode(word, kappa) == expected
            else:
                # One out-of-guarantee case exercises the rejection path.
                assert (r, s, m, len(expected)) == (7, 13, 56, 3)
                assert decode(word, kappa) is None
            counts[len(expected)] += 1
    if use_extra:
        assert counts == {0: 180, 1: 12, 2: 1}
    else:
        assert counts == {0: 164, 1: 20, 2: 1, 3: 1}
    print("Direct batches by number of hits", dict(sorted(counts.items())))


def full_checks(split, kappa):
    assert fmpz(R).is_prime() and R % 12 == 11
    assert 3*R**2 > 4*B**4 and R*((R+1)//2) < (1 << 64)
    assert kappa not in (1, R-1) and square(kappa)
    assert not square(-3*pow(kappa, -1, R))
    rng = Random(30_030)
    positions = four(*split[:2])+four(*split[-2:])
    for _ in range(48):
        positions.extend(four(*sorted(rng.sample(split, 2))))
    assert len(set(positions)) == len(positions)
    pairs = [rng.sample(positions, 2) for _ in range(512)]
    trials = [[]] + [[p] for p in positions] + pairs
    for hits in trials:
        assert decode(planted(hits, kappa), kappa) == sorted(hits)
    print("Full-grid coordinate tests", len(trials))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    controls(use_extra=False)
    controls(use_extra=True)
    split, A = parameters()
    kappa = (2*pow(3, M, R)*(A % R)**2+1) % R
    assert kappa == 3_478_188_542
    full_checks(split, kappa)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
