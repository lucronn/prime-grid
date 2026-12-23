"""Test a two-term rotation identity and reconstruct small prime coordinates."""

from collections import Counter
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz, nmod_poly

from proth_eta import EXPONENT, WIDTH, decode, generator, pentagonal
from proth_eta_sparse import candidate


def product_checks(size=10_000):
    limit = 5*size
    euler = nmod_poly(pentagonal(1, limit), 2)
    product = euler * nmod_poly(pentagonal(12, limit), 2)**3
    corrected = hits = primes = 0
    for k in range(size):
        n = 24*k+17
        first = int(product[5*k+2])
        second = int(product[(k-7)//5]) if k >= 7 and k % 5 == 2 else 0
        truth = prod(e+1 for _, e in fmpz(n).factor()) % 4 == 2
        assert first ^ second == truth
        corrected += second
        hits += truth
        primes += bool(fmpz(n).is_prime())
    assert (primes, hits) == (2657, 3077)
    print("Product coefficients", size, "primes", primes, "hits", hits,
          "necessary corrections", corrected)


def many_rotations(size=512):
    primes = [p for p in range(5, 200, 24) if fmpz(p).is_prime()]
    cap = (24*size+17)*max(primes)
    counts = Counter()
    for b in range(1, isqrt(cap)//6+1, 2):
        for x in range(1, isqrt(cap-36*b*b)+1, 2):
            if x % 3:
                counts[x*x+36*b*b] += 1
    for k in range(size):
        n = 24*k+17
        truth = sum(isqrt(n-y*y)**2 == n-y*y for y in range(4, isqrt(n)+1, 4))
        for ell in primes:
            correction = counts[n//ell] if n % ell == 0 else 0
            assert counts[ell*n]+correction == truth
    print("Rotations", primes, "checks", len(primes)*size)


def rotated_pairs(number):
    """Read one product coefficient using its triangular and pentagonal supports."""
    if number % 24 != 13 or number < 37:
        return []
    if number >= 1 << 53:
        raise ValueError("the direct small-example loop has a 53-bit limit")
    index = (number-37)//24
    result = []
    for start in range(0, isqrt(index//6)+1, 32_768):
        i = np.arange(start, min(start+32_768, isqrt(index//6)+1), dtype=np.int64)
        rest = index-6*i*(i+1)
        discriminant = 24*rest[rest >= 0]+1
        # Binary64 exactly represents each integer here. Test the rounded
        # roots by integer multiplication so only perfect squares can pass.
        x = np.rint(np.sqrt(discriminant)).astype(np.int64)
        for offset in np.flatnonzero(x*x == discriminant):
            a, b = int(x[offset]), 2*(start+int(offset))+1
            assert a*a+36*b*b == number
            result.append((a, b))
    return result


def signed_coefficient(pairs):
    value = 0
    for x, b in pairs:
        j = (1-(x if x % 3 == 1 else -x))//6
        value += (-1 if (j+(b-1)//2) % 2 else 1)*b
    return value


def invert(n, coefficient):
    """Recover the unique original pair when n is prime."""
    y = 6*abs(coefficient)
    x = isqrt(5*n-y*y)
    assert x*x+y*y == 5*n
    options = []
    for sign in (1, -1):
        a = x+2*sign*y
        v = y-2*sign*x
        if a % 5 == v % 5 == 0:
            options.append((abs(a)//5, abs(v)//5))
    assert len(options) == 1
    a, v = options[0]
    assert a*a+v*v == n and a % 2 and v % 4 == 0
    return a, v


def sample(depth, start, stop, expected, hits):
    length = stop-start+1
    modulus = generator()
    inverse = modulus.inverse_series_trunc(length)
    bits = sum(int(value) << k for k, value in enumerate(inverse))
    window = 0
    recovered = []
    for t in range(start, stop):
        n = candidate(depth, t)
        first = rotated_pairs(5*n)
        second = rotated_pairs(n//5) if n % 5 == 0 else []
        value = signed_coefficient(first)
        bit = (value+len(second)) % 2
        if bit:
            window ^= (bits << (t-start+1)) >> (length-WIDTH)
        assert bit == prod(e+1 for _, e in fmpz(n).factor())//2 % 2
        if fmpz(n).is_prime():
            assert len(first) == 1 and not second
            invert(n, value)
            recovered.append(t)
    window &= (1 << WIDTH)-1
    assert window == expected
    labels = decode([(window >> i) & 1 for i in range(WIDTH)], length, modulus)
    assert [j+start-1 for j in labels] == hits
    print("Depth", depth, "window", f"{window:013x}", "raw", hits, "primes", recovered)


def support_checks():
    # Where two rows overlap, (i-j)(i+j+1) fixes a divisor of their gap / 6.
    rows = {k: {k-6*i*(i+1) for i in range(isqrt(k//6)+1) if 6*i*(i+1) <= k}
            for k in range(101, 2500, 17)}
    for j, row in rows.items():
        for k in rows:
            if k >= j:
                continue
            gap, rem = divmod(j-k, 6)
            bound = 0 if rem else prod(e+1 for _, e in fmpz(gap).factor())
            assert len(row & rows[k]) <= bound
    assert all((e+1)**4 <= 4**4*2**e for e in range(7))
    assert 7**4 < 2*6**4
    assert 4*(83_048_180+13+4) <= EXPONENT-2
    assert 2*(166_096_400+2) < EXPONENT-2


if __name__ == "__main__":
    clock = process_time()
    product_checks()
    many_rotations()
    support_checks()
    sample(15, 1, 55, 0xC2E7400000000, [37, 49])
    sample(15, 407, 465, 0x5015C4C65B73A, [414, 433])
    sample(17, 1, 55, 0x1D8A9A2D6DCE8, [6, 29])
    print("CPU seconds", round(process_time()-clock, 3))
