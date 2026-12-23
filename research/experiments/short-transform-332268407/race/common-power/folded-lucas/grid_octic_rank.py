"""Root-parity controls and a finite ceiling for rank tests on the octic grid."""
from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import (ctx, fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx,
                   fmpz_poly, nmod_poly)

from grid_octic import COUNT, DIGEST, FIRST, LIMIT, R, STEP, value

COEFFS = [1, 0, 0, -8, 58, -96, 88, -64, 28]
POLY = fmpz_poly(COEFFS)
BUDGET = 1_760_000


def local_roots(p, exponent):
    """Enumerate the roots for a supplied prime power and check each lift."""
    assert p > 7 and p % 48 in (1, 7) and fmpz(p).is_prime()
    roots = fmpz_mod_poly_ctx(p)(COEFFS).roots()
    assert len(roots) == 8 and all(m == 1 for _, m in roots)
    derivative = POLY.derivative()
    result = []
    for a, _ in roots:
        z = int(a)
        inv = pow(int(derivative(z)), -1, p)
        modulus = p
        for _ in range(1, exponent):
            quotient, remainder = divmod(value(z), modulus)
            assert remainder == 0
            z += modulus*((-quotient)*inv % p)
            modulus *= p
        assert 0 <= z < modulus and value(z) % modulus == 0
        result.append(z)
    assert len(set(result)) == len(result)
    return result


def parity_reader(t, components):
    """A reference calculation for small controls. It requires the local components."""
    n = value(t)
    assert prod(p**e for p, e in components) == n
    assert len({p for p, _ in components}) == len(components)
    counts = [len(local_roots(p, e)) for p, e in components]
    count = prod(counts)
    assert count % 8 == 0
    return count, (count//8) % 2


def visible():
    """Count roots directly at the visible prime without using local components."""
    n = value(4)
    hits = []
    for start in range(0, n, 1 << 16):
        points = np.arange(start, min(n, start+(1 << 16)), dtype=np.int64)
        values = np.zeros_like(points)
        for c in reversed(COEFFS):
            values = (values*points+c) % n
        hits.extend(points[values == 0].tolist())
    assert n == 1062913 and hits == sorted(local_roots(n, 1))
    print("Visible N and roots", n, hits)


def scaled():
    """Use small labels with known decompositions, including a nonsquarefree case."""
    controls = [v << r for r in (3, 6, 9) for v in range(11, 220, STEP)]
    controls.extend([18, 14459 << 3])
    histogram = Counter()
    rank_counts = Counter()
    exceptional = int(POLY.resultant(fmpz_poly([-18, 1])))
    assert exceptional == value(18) == 193*1410334369
    for t in controls:
        n = value(t)
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        count, mark = parity_reader(t, factors)
        assert n % 7 == 5 and bool(mark) == bool(fmpz(n).is_prime())
        histogram[count] += 1
        # This matrix has a nonzero two-minor T-18 and determinant F(T)(T-18).
        m = [[1, t, 0], [t, t*t+t-18, 0], [1, t, n]]
        for p, _ in factors:
            rank = fmpz_mod_mat(m, fmpz_mod_ctx(p)).rank()
            assert rank == (1 if (t-18) % p == 0 else 2)
            if rank < 2:
                assert exceptional % p == 0
            rank_counts[rank] += 1
    assert value(14459 << 3) % 97**2 == 0
    assert histogram == {8: 6, 64: 14, 512: 14, 4096: 11, 32768: 1, 2097152: 1}
    assert rank_counts == {1: 2, 2: 130}
    print("Toy labels and root-count histogram", len(controls), dict(sorted(histogram.items())))
    print("Local rank histogram", dict(sorted(rank_counts.items())))

    tests = hits = 0
    for r in range(27, 97, 3):
        q = 1 << (3*r+3)
        for v in range(11, 1100, STEP):
            t = v << r
            n = value(t)
            if 4*n >= q**3:
                continue
            assert n % q == 1 and n % 7 == 5
            passed = pow(7, (n-1)//2, n) == n-1
            assert passed == bool(fmpz(n).is_prime())
            if passed:
                assert parity_reader(t, [(n, 1)]) == (8, 1)
                hits += 1
            tests += 1
    assert (tests, hits) == (785, 12)
    print("Scaled Euler decisions and prime root checks", tests, hits)


def sieve(limit):
    mask = np.ones(limit+1, dtype=bool)
    mask[:2] = False
    for p in range(2, isqrt(limit)+1):
        if mask[p]:
            mask[p*p::p] = False
    return np.flatnonzero(mask)


def screen():
    """Independently obtain every root with FLINT, including the empty cases."""
    flags = bytearray([1])*COUNT
    classes = Counter()
    for p in sieve(LIMIT).tolist():
        roots = nmod_poly(COEFFS, p).roots()
        if p <= 7:
            pairs = sorted((int(a), m) for a, m in roots)
            assert pairs == ([(1, 1), (2, 4), (3, 1), (6, 1)] if p == 7 else [])
            if p in (2, 7):
                assert value(pow(2, R, p)*FIRST) % p
            continue
        assert len(roots) == (8 if p % 48 in (1, 7) else 0)
        if not roots:
            continue
        classes[p % 48] += 1
        multiplier = pow(2, R, p)
        inverse = pow(multiplier*STEP, -1, p)
        for a, m in roots:
            assert m == 1
            j = (int(a)-multiplier*FIRST)*inverse % p
            assert value(multiplier*(FIRST+j*STEP)) % p == 0
            flags[j::p] = bytes(1+(COUNT-1-j)//p)
    assert classes == {1: 5080, 7: 5133}
    digest = sha256(flags).hexdigest()
    assert digest == DIGEST and flags.count(1) == 8803028
    print("Sieve survivors and SHA-256", flags.count(1), digest)
    return flags.count(1)


def ceiling(survivors):
    """Count eligible primes above the cutoff in ascending order, independently."""
    assert sum(c*c for c in COEFFS) == 25269 < 160**2
    bound = (fmpz(160)*25600)**80000
    assert bound.bit_length() == 1757263 <= BUDGET
    assert LIMIT+1 == 2**20
    capacity = BUDGET//20
    small = sieve(isqrt(COUNT))
    total = cover = budget_cover = 0
    last = None
    for low in range(LIMIT+1, COUNT, 1 << 20):
        high = min(COUNT, low+(1 << 20))
        mask = np.ones(high-low, dtype=bool)
        for p in small:
            if p*p >= high:
                break
            mask[(-low) % p::p] = False
        primes = np.flatnonzero(mask)+low
        primes = primes[(primes % 48 == 1) | (primes % 48 == 7)]
        exclusions = 8*(1+(COUNT-1)//primes)
        cover += int(exclusions.sum())
        if total < capacity and len(primes):
            take = min(capacity-total, len(primes))
            budget_cover += int(exclusions[:take].sum())
            last = int(primes[take-1])
        total += len(primes)
    assert (total, cover) == (212925, 7138080)
    assert (capacity, last, budget_cover) == (88000, 11974663, 4993376)
    assert survivors-budget_cover == 3809652
    print("Resultant bit bound, prime capacity, final prime", bound.bit_length(), capacity, last)
    print("Budget cover ceiling and generic floor", budget_cover, survivors-budget_cover)
    print("All eligible primes below width and cover ceiling", total, cover)


def main():
    ctx.threads = 1
    start = process_time()
    assert POLY == value(fmpz_poly([0, 1]))
    assert POLY.factor()[1] == [(POLY, 1)]
    assert COUNT == 28758602 and FIRST+STEP*(COUNT-1) == 536838145
    assert R % 3 == 0 and FIRST % 14 == 11 and R > 8*29
    visible()
    scaled()
    ceiling(screen())
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
