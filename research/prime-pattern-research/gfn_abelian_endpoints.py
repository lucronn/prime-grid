"""Abelian endpoint obstruction. All finite checks use ordinary integers."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, log2


SINGLE_SHA = "37a05ef0e07947c581809fb196ea4e05007f07e0f5ccf9bd737e8f8c90e0b039"
JOINT_END = {(8, 5): 2452, (8, 7): 4325, (8, 10): 6812,
             (16, 5): 1235, (16, 7): 6568, (16, 10): 62887}


def constants():
    # Compare 4*184*log(2) / log(7/2) to consecutive integers.
    assert 7**407 < 2**(407+4*184)
    assert 7**408 > 2**(408+4*184)
    for multiplier, limit in ((1, 64), (407, 72)):
        # Depth saved relative to a half-power, allowing a final denominator.
        ratio = multiplier*(1 << 23)*((1 << 40)+1)
        assert 2**(limit-1) < ratio <= 2**limit
        seconds = 1570382*limit*0.007252794350
        print("Multiplier, depth bound, nominal paid T4-days", multiplier, limit, seconds/86400)
    print("Log2 uniform cap", log2(407)+24)


def descent():
    cases = units = pairs = 0
    for A in (2, 4, 8, 16, 32, 64):
        for m in range(1, 513):
            w = gcd(A, m)
            h = next(j for j in range(1, m+1) if gcd(j*(1+w*j), m) == 1)
            u = 1+w*h
            assert gcd(u-1, m) == w and gcd(u, m) == 1
            cases += 1
            if m > 31:
                continue
            inverse = pow(h, -1, m)
            for v in range(1, m+1):
                if gcd(v, m) != 1 or (v-1) % w:
                    continue
                units += 1
                for s, t in product(range(m), repeat=2):
                    if ((u-1)*t-(v-1)*s) % m:
                        continue
                    assert (w*t-(v-1)*s*inverse) % m == 0
                    pairs += 1
    assert (cases, units, pairs) == (3072, 1710, 50718)
    print("Descent cases, automorphisms, commuting pairs", cases, units, pairs)


def small_primes(bound):
    return [x for x in range(2, bound+1)
            if all(x % j for j in range(2, isqrt(x)+1))]


def fields(d, limit):
    """All primes p = 1 + d*k with 1 <= k <= limit."""
    keep = bytearray([1])*(limit+1)
    for ell in small_primes(isqrt(1+d*limit)):
        if d % ell == 0:
            continue
        r = pow(-d, -1, ell)
        if 1+r*d == ell:
            r += ell
        if r <= limit:
            keep[r::ell] = bytes((limit-r)//ell+1)
    for k in range(1, limit+1):
        if keep[k]:
            yield k, 1+d*k


def orientation(d, k, p, factors, start):
    for a in range(start, p):
        z = pow(a, k, p)
        if all(pow(z, d//ell, p) != 1 for ell in factors):
            assert pow(z, d, p) == 1
            return z
    raise ValueError("no orientation")


def single(A, h, start, limit, digest):
    d = A*h
    factors = [ell for ell in small_primes(d) if d % ell == 0]
    tables = [Counter(), Counter()]
    count = 0
    for k, p in fields(d, limit):
        count += 1
        z = orientation(d, k, p, factors, start)
        mark = pow(z, h, p)
        u = pow(z, d//8, p)
        for j, value in enumerate((3, 1+u+pow(u, 3, p))):
            x = pow(value, k, p)
            if pow(x, h, p) != mark:
                continue
            e = next(t for t in range(1, d, A) if pow(z, t, p) == x)
            assert pow(value, (p-1)//2, p) == p-1
            tables[j][e] += 1
            digest.update(f"{A},{d},{k},{j},{e}\n".encode())
    print("Single A, d, fields, (distinct, matches, min, max)", A, d, count,
          [(len(t), sum(t.values()), min(t.values()), max(t.values())) for t in tables])
    return tables


def marginal_checks():
    pilot = single(8, 5, 2, 65536, sha256())
    assert pilot[0] == {1: 4782, 25: 291}
    digest = sha256()
    for A in (8, 16):
        for h in (5, 7, 20, 25):
            d = A*h
            for table in single(A, h, 5, 24576, digest):
                assert set(table) == set(range(1, d, A))
                assert len({5*e % d for e in table}) == h//gcd(h, 5)
    assert digest.hexdigest() == SINGLE_SHA
    print("Marginal SHA256", digest.hexdigest())


def joint(A, h):
    d = A*h
    factors = [ell for ell in small_primes(d) if d % ell == 0]
    target = set(product(range(1, d, A), repeat=2))
    seen = set()
    count = matches = orientations = 0
    for k, p in fields(d, 65536):
        count += 1
        if p % 3 != 2:
            continue
        x = pow(3, k, p)
        mark = pow(x, h, p)
        u = pow(mark, A//8, p)
        y = pow(1+u+pow(u, 3, p), k, p)
        if pow(y, h, p) != mark:
            continue
        matches += 1
        z = orientation(d, k, p, factors, 5)
        exponents = {pow(z, j, p): j for j in range(1, d, 2)}
        e, f = exponents[x], exponents[y]
        for j in range(e % A, d, A):
            if gcd(j, d) != 1:
                continue
            inverse = pow(j, -1, d)
            a, b = inverse*e % d, inverse*f % d
            root = pow(z, j, p)
            assert pow(root, h, p) == mark
            assert pow(root, a, p) == x and pow(root, b, p) == y
            seen.add((a, b))
            orientations += 1
        if seen == target:
            break
    assert seen == target and k == JOINT_END[A, h]
    print("Joint A, h, fields, last k, matches, orientations, pairs",
          A, h, count, k, matches, orientations, len(seen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact integer checks")
    constants()
    descent()
    marginal_checks()
    for size, quotient in JOINT_END:
        joint(size, quotient)
