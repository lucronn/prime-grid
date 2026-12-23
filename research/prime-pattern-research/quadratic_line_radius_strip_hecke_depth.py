"""Exact next-digit coefficients on the four order-nine screens."""

from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

from flint import fmpz

from quadratic_line_radius_strip_anchored import marker, square, symbol
from quadratic_line_radius_strip_cofactor import combine, screen_root
from quadratic_line_radius_strip_crossing_lift import lift
from structure import primes_through


def signed_progression(A, target):
    # Exactly one sign of each odd parameter has the selected residue.
    r = next(t for t in range(1, 162, 2) if (A-3*t*t) % 243 == target)
    top = isqrt((A-1)//3)
    return range((r+top) % 162-top, top+1, 162)


def direct(A, Q, target, limit=None):
    marks = positions = 0
    for u in signed_progression(A, target)[:limit]:
        if gcd(u, Q) == 1:
            marks += marker(A-3*u*u)
            positions += 1
    return positions, marks


def sift(A, Q, target, stats):
    values = signed_progression(A, target)
    length = len(values)
    assigned = bytearray(length)
    control = [0, 0]
    marks = positions = 0
    bound = int(A**(1/3))+1
    assert bound**3 > A and Q < bound
    for q in primes_through(bound)[2:]:
        if symbol(3*A, q) < 0:
            continue
        r = int(fmpz((A*pow(3, -1, q)) % q).sqrtmod(q))
        for t in {r, -r}:
            start = (t-values.start)*pow(162, -1, q) % q
            for i in range(start, length, q):
                if assigned[i]:
                    continue
                if values[i] % Q == 0:
                    assigned[i] = 1
                    continue
                assigned[i] = 1
                n = A-3*values[i]**2
                assert n % q == 0
                quotient = n//q
                if quotient % q:
                    bit = int(square(quotient))
                    stats["exact single"] += 1
                else:
                    bit = marker(n)
                    stats["repeated"] += 1
                marks += bit
                positions += 1
                if i < 512:
                    control[0] += 1
                    control[1] += bit
    for i, used in enumerate(assigned):
        if used:
            continue
        u = values[i]
        assert u % Q
        bit = int(fmpz(A-3*u*u).is_prime())
        stats["rough"] += 1
        marks += bit
        positions += 1
        if i < 512:
            control[0] += 1
            control[1] += bit
    assert tuple(control) == direct(A, Q, target, 512)
    return positions, marks


def small_control(A, Q):
    # Independent unsigned enumeration of all three children together.
    result = {t: [0, 0] for t in (1, 82, 163)}
    for u in range(1, isqrt((A-1)//3)+1, 2):
        n = A-3*u*u
        if n % 81 == 1 and gcd(u, Q) == 1:
            counts = result[n % 243]
            counts[0] += 1
            counts[1] += marker(n)
    return list(map(tuple, result.values()))


def isolated():
    p = 51_200_101
    count = 0
    for limit in (43, 127):
        primes = primes_through(limit)[2:]
        v, period = 1, 24*p
        for q in primes:
            if q == 43:
                r, power = screen_root(p), 43**10
            else:
                r = next(t for t in range(q) if symbol(3*p+9*t*t, q) == -1)
                power = q
            v = combine(v, period, r, power)
            period *= power
        assert period == 24*p*prod(primes)*43**9
        for q in [t for t in primes_through(limit+100) if t > limit
                  and symbol(-3*p, t) == 1][:3]:
            root = next(t for t in range(q) if (p+3*t*t) % q == 0)
            for j in (1, 2, 3):
                r = lift(root, q, j, lambda t: p+3*t*t, lambda t: 6*t)
                if (p+3*r*r) % q**(j+1) == 0:
                    r += q**j
                offset = combine(v, period, r, q**(j+1))
                base = p+3*offset*offset
                assert base % q**j == 0 and base % q**(j+1)
                assert base % 43**9 == 0 and base % 43**10
                assert base % 16 == 8 and gcd(offset, 3*43*p*q) == 1
                assert all(symbol(3*base, t) == -1 for t in primes if t != 43)
                for e in (1, 2, 3, 4):
                    A = p**(2*e)*base
                    k = p**e*offset
                    top = isqrt((A-1)//3)
                    D = 3
                    while D <= top:
                        D *= 3
                    assert 0 < k <= top < 2*D-k and (A-3*k*k) % 81 == 1
                    n = A-3*k*k
                    assert n == p**(2*e+1)
                    assert marker(n) ^ marker(n//(p*p)) == 1
                    count += 1
    print("Isolated signed pairs", count)
    assert count == 72


def main():
    screens = ((1321, 2203**2), (1321, 2251**2), (7**3, 1321**3), (43**9,))
    stats = Counter()
    for factors in screens:
        R = prod(factors)
        Q = prod(q for q in primes_through(2251) if R % q == 0)
        for m in range(2, 36, 3):
            A = 8*m*R
            if gcd(m, Q) != 1 or A % 9 != 4:
                continue
            start = process_time()
            if Q == 43:
                results = [sift(A, Q, 1, stats)]
            else:
                results = [direct(A, Q, t) for t in (1, 82, 163)]
                assert sum(n for _, n in results) % 2 == 0
                if R < 10**10:
                    assert results == small_control(A, Q)
            print("R, m, (positions, marks), CPU", R, m, results,
                  round(process_time()-start, 4))
            if any(n % 2 for _, n in results) or R > 10**10:
                break
    print("Large target checks", dict(stats))
    isolated()


if __name__ == "__main__":
    main()
