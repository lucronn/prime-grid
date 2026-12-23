"""A common exponent on the smooth part of the live determinant-58 pool."""

from hashlib import sha256
from math import ceil, comb, gcd, isqrt, log, log1p, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly

from proth_cm58momgen import primes
from proth_cm58wrapguide import FIRST, M, N, SIZE, mask

LAST = FIRST + 6*(SIZE-1)
ROOT = isqrt(LAST)
LIMIT = 1 << 20
CHUNK = 1 << 21


def powers(bound):
    """Every prime power at most LAST with base in [5,bound]."""
    for p in primes(bound):
        if p < 5:
            continue
        power = p
        while power <= LAST:
            yield p, power
            power *= p


def residuals(live):
    """Remove factors through sqrt(LAST). Each remaining cofactor is one or prime."""
    flags = np.frombuffer(live, dtype=np.uint8)
    steps = [(p, a, -FIRST*pow(6, -1, a) % a) for p, a in powers(ROOT)]
    for start in range(0, SIZE, CHUNK):
        row = FIRST + 6*np.arange(start, start+CHUNK, dtype=np.uint32)
        for p, a, offset in steps:
            i = (offset-start) % a
            if i < CHUNK:
                row[i::a] //= p
        keep = np.flatnonzero(flags[start:start+CHUNK])
        yield start+keep, row[keep]


def odd_exponent(bound):
    half = fmpz(1)
    parts = [fmpz(p) for p, _ in powers(bound)]
    while len(parts) > 1:
        if len(parts) % 2:
            half *= parts.pop()
        parts = [a*b for a, b in zip(parts[::2], parts[1::2], strict=True)]
    half *= parts[0]
    return 29*half**2


def threshold(mean):
    return ceil(log(0.5)/log1p(-mean/N))


def odds(active, floor):
    """Charge as failures all cases with more than eight prime inputs."""
    for mean in (1.5, 1.78825, 2.2):
        p = arb(str(mean))/N
        probability = sum(comb(active, r)*p**r*(1-p)**(active-r) for r in range(1, 9))
        if mean >= floor:
            assert probability > arb(1)/2
        print("Mean, modeled success through eight", mean, probability.str(13))
    traffic = active*(M+28)*(M-1)/8
    print("Dense minimum bytes, single-write years", (active*(M+28)+7)//8,
          traffic/320e9/31536000)


def census(live):
    histogram = np.zeros(LIMIT+2, dtype=np.int64)
    for indices, row in residuals(live):
        assert np.all((row == 1) | (row > ROOT))
        for i, p in zip(indices[::4096].tolist(), row[::4096].tolist(), strict=True):
            factors = fmpz(FIRST+6*i).factor()
            assert p == max([int(q) for q, _ in factors if q > ROOT], default=1)
        histogram += np.bincount(np.minimum(row, LIMIT+1), minlength=len(histogram))
    totals = histogram.cumsum()
    assert totals[-1] == N
    digest = sha256(histogram.astype("<i8")).hexdigest()
    assert digest == "54f2b159ecc6209f1af75adc3215187344b522c48aa8138b148f3850e156dddd"
    print("Counts SHA-256", digest)
    for bound in (ROOT, 32768, 65536, 131072, 262144, 524288, LIMIT):
        print("Bound, smooth live count", bound, totals[bound])
    for mean, expected in ((1.78825, 71341), (1.5, 169657)):
        wanted = threshold(mean)
        bound = int(np.searchsorted(totals, wanted))
        assert ROOT < bound <= LIMIT and bound == expected and fmpz(bound).is_prime()
        exponent = odd_exponent(bound)
        p = arb(str(mean))/N
        n = int(totals[bound])
        assert (1-p)**wanted < arb(1)/2 < (1-p)**(wanted-1)
        print("Mean, target, bound, before, after, odd bits, exponent SHA-256",
              mean, wanted, bound, totals[bound-1], n, exponent.bit_length(),
              sha256(int(exponent).to_bytes((exponent.bit_length()+7)//8, "little")).hexdigest())
        odds(n, mean)


def recover(value, m):
    """Read elementary symmetric coefficients as integer digits, find their roots."""
    r = (value.bit_length()-1)//m
    if r > 8 or 63*r > m:
        return None
    width = (1 << max(1, 63*r))-1
    coeffs = [(value >> (m*j)) & width for j in range(r+1)]
    assert coeffs[0] == 1
    poly = fmpz_poly([(-1)**j*e for j, e in enumerate(coeffs)][::-1])
    result = []
    for k, multiplicity in poly.roots():
        s = isqrt(int(k)//29)
        assert 29*s*s == k and (s-FIRST) % 6 == 0 and multiplicity == 1
        result.append((s-FIRST)//6)
    assert len(result)+1 == len(coeffs)
    assert all(0 <= i < SIZE for i in result)
    return sorted(result)


def digit_checks():
    """Use 509-bit spacing, which is sufficient to prevent all carries through eight."""
    rng = Random(2026121865)
    for r in range(10):
        for _ in range(32):
            indices = sorted(rng.sample(range(SIZE), r))
            g = prod(1+((29*(FIRST+6*i)**2) << 509) for i in indices)
            assert recover(g, 509) == (indices if r <= 8 else None)
    print("Synthetic sparse products through degree nine", 10*32)


def reduced():
    """Small complete chains, including cases with multiple prime hits."""
    checked = 0
    for m, start, stop in [(127, 0, 12), (311, 0, 12), (311, 0, 64), (679, 69, 159)]:
        rows = [(i, FIRST+6*i) for i in range(start, stop)]
        a = prod(1+((29*s*s) << m) for i, s in rows)
        expected = [i for i, s in rows if fmpz(1+((29*s*s) << m)).is_prime()]
        odd = 29
        for i, s in rows:
            odd = odd//gcd(odd, 29*s*s)*(29*s*s)
        start = process_time()
        residue = pow(fmpz(3), odd << (m-1), fmpz(a))
        value = gcd(a, 1+int(residue))
        got = recover(value, m)
        shared = process_time()
        separate = []
        for i, s in rows:
            n = fmpz(1+((29*s*s) << m))
            if pow(fmpz(3), (n-1)//2, n) == n-1:
                separate.append(i)
        done = process_time()
        assert got == expected == separate
        print("Direct chain, M, modulus bits, odd bits, prime labels", m, a.bit_length(),
              odd.bit_length(), got)
        print("Shared, separate CPU ms", (shared-start)*1000, (done-shared)*1000)
        checked += len(rows)
    print("Small labels checked", checked)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    reduced()
    digit_checks()
    controls = process_time()
    live = mask()
    loaded = process_time()
    census(live)
    print("CPU reduced, mask, census, total", controls-started, loaded-controls,
          process_time()-loaded, process_time()-started)

