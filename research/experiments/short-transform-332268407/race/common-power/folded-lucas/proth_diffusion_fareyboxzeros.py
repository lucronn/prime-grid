"""Exact zero symbols for fixed Jacobi probes on the full quadratic pool."""

from hashlib import sha256
from math import ceil, isqrt, log, log1p
from time import process_time

from flint import ctx, fmpz
import numpy as np

from proth_diffusion_fareyjumprows import (
    FIRST, MASK_HASH as PRIOR_HASH, N as PRIOR_N, SIZE, U, mask as prior_mask,
)


R = (U-2)//3
M = 2*U+1
LIMIT = 1 << 16
N = 13_886_960
MASK_HASH = "fd3697af0eca42b48669c30f1d04e8437c8dc24abc4953d4ea884a2905e61ffd"


def primes(low, high):
    """Segment of odd primes, low and high even, sqrt(high) < low."""
    small = bytearray([1])*(isqrt(high)+1)
    segment = bytearray([1])*((high-low)//2)
    for p in range(3, len(small), 2):
        if not small[p]:
            continue
        if p*p < len(small):
            small[p*p::2*p] = bytes(len(range(p*p, len(small), 2*p)))
        start = (-(low+1)*pow(2, -1, p)) % p
        segment[start::p] = bytes(len(range(start, len(segment), p)))
    indices = np.flatnonzero(np.frombuffer(segment, dtype=np.uint8))
    return 2*indices.astype(np.uint64)+low+1


def witnesses(low, high, limit):
    """Each prime determines at most one allowed signed constant per power."""
    assert high <= 1 << 28 and low > 2*limit
    ps = primes(low, high)
    y = np.full(ps.shape, 2, dtype=np.uint64)
    for bit in bin(R)[3:]:
        y = y*y
        if bit == "1":
            y += y
        y %= ps
    z = y
    for j in (1, 2, 3):
        selected = ((z < limit) & (z % 2 == 1)) | ((z+limit > ps) & (z % 2 == 0))
        for p, residue in zip(ps[selected], z[selected]):
            p, residue = int(p), int(residue)
            a = -residue if residue < limit else p-residue
            assert abs(a) < limit and a % 2 and (pow(2, j*R, p)+a) % p == 0
            yield p, j, a
        if j < 3:
            z = z*y % ps


def hits(p):
    """Progressions from the two roots of -58."""
    if pow(-58, (p-1)//2, p) != 1:
        return []
    root = int(fmpz(p-58).sqrtmod(p))
    coeff = pow(58*pow(2, U, p), -1, p)
    inv = pow(6, -1, p)
    result = []
    for sign in (-1, 1):
        start = (sign*root*coeff-FIRST)*inv % p
        result.extend(range(start, SIZE, p))
    return sorted(result)


def tonelli(a, p):
    """Square root by successive reduction of the order of y."""
    if pow(a, (p-1)//2, p) != 1:
        return None
    d = p-1
    k = 0
    while d % 2 == 0:
        d //= 2
        k += 1
    z = 2
    while pow(z, (p-1)//2, p) == 1:
        z += 1
    omega = pow(z, d, p)
    y = pow(a, d, p)
    x = pow(a, (d+1)//2, p)
    while y != 1:
        h, t = 0, y
        while t != 1:
            h += 1
            t = t*t % p
        assert h < k
        b = pow(omega, 1 << (k-h-1), p)
        x, omega = x*b % p, b*b % p
        y = y*omega % p
        k = h
    assert (x*x-a) % p == 0
    return x


def folded(p, j, a):
    """Independent root calculation with no large exponent."""
    c = 928*(-a)**(6//j)
    x = tonelli(-c % p, p)
    if x is None:
        return []
    inv = pow(6*c, -1, p)
    return sorted(i for r in (-x, x) for i in range((r-c*FIRST)*inv % p, SIZE, p))


def wider():
    for k in range(4, 16):
        yield from witnesses(k << 22, (k+1) << 22, LIMIT)


def investigate_short():
    short = []
    # Extend the original 24 probes to p < 2^28.
    for k in range(4, 16):
        short.extend(witnesses(k << 24, (k+1) << 24, 8))
    assert short == [(190_977_169, 3, 5)] and not hits(short[0][0])
    print("Original 24 probes below 2^28", short)
    # For ±1 the order divides one of 2R, 4R, 6R.
    assert R == 43*1_287_569 and fmpz(1_287_569).is_prime()
    factors = set()
    for k in (2, 4, 6):
        for p, _ in fmpz((1 << (43*k))-1).factor():
            if p > 1 << 24:
                factors.add(int(p))
    for t in range(7, 50_000):
        p = 1+2*1_287_569*t
        y = pow(2, R, p)
        if (pow(y, 4, p) == 1 or pow(y, 6, p) == 1) and fmpz(p).is_prime():
            factors.add(p)
    assert all(not hits(p) for p in factors)
    print("Large prime divisors of ±1 probes in the order search", sorted(factors))


def extend(live, report=False):
    assert sha256(live).hexdigest() == PRIOR_HASH
    rows = sorted(wider(), key=lambda row: (abs(row[2]), row))
    assert abs(rows[0][2]) >= 8
    seen = set()
    raw = 0
    all_hits = set()
    fresh = []
    secondary = set()
    for p, j, a in rows:
        if report:
            assert fmpz(p).is_prime()
            alternate = folded(p, j, a)
            assert alternate == hits(p)
            secondary.update(alternate)
        if p in seen:
            continue
        seen.add(p)
        for i in hits(p):
            raw += 1
            all_hits.add(i)
            if live[i]:
                assert (1+29*pow(2, M, p)*(FIRST+6*i)**2) % p == 0
                fresh.append((i, p, j, a))
                live[i] = 0
    digest = sha256(live).hexdigest()
    remaining = live.count(1)
    if report:
        assert secondary == all_hits
        print("Witness pairs, distinct primes, raw by prime, distinct indices",
              len(rows), len(seen), raw, len(all_hits))
        print("Fresh labels, distinct new primes, first in |a| order",
              len(fresh), len({p for i, p, j, a in fresh}), fresh[:4])
        print("First index, last index", min(fresh), max(fresh))
        print("Fresh by odd bound", [(b, sum(abs(a) < b for i, p, j, a in fresh))
                                     for b in (8, 16, 256, 4096, LIMIT)])
        print("Survivors and digest", remaining, digest, flush=True)
        tests = ceil(log(0.5)/log1p(-1.78825/remaining))
        print("Tests, years, selection seconds",
              tests, (1000+(tests+1)*2_300_000)/31_536_000, 26_935_000/remaining)
    assert remaining == PRIOR_N-len(fresh)
    assert remaining == N and digest == MASK_HASH
    return live


def mask():
    return extend(prior_mask())


if __name__ == "__main__":
    ctx.threads = 1
    assert M == 6*R+5 and M == 332_192_807
    begin = process_time()
    live = prior_mask()
    middle = process_time()
    extend(live, True)
    end = process_time()
    investigate_short()
    print("CPU prior mask, extension with independent roots, short-probe controls",
          round(middle-begin, 5), round(end-middle, 5), round(process_time()-end, 5))
