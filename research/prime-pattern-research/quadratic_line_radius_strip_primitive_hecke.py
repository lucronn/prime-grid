"""Exact small Sturm controls and direct primitive parity on the p-power family."""

from math import gcd, isqrt

from structure import primes_through


STURM = 21
SPLIT_INDICES = range(1, STURM + 1, 3)
OUTPUT_INDICES = range(2, STURM + 1, 3)


def euler_product(limit, steps):
    """Multiply E(q^d) for d in steps by Euler's pentagonal formula modulo two."""
    bits = 1
    mask = (1 << (limit+1)) - 1
    for d in steps:
        product = bits
        k = 1
        while d*k*(3*k-1)//2 <= limit:
            for sign in (-1, 1):
                product ^= bits << (d*k*(3*k+sign)//2)
            k += 1
        bits = product & mask
    return bits


def eta(limit):
    bits = euler_product(limit//3, (1, 3, 4, 8))
    return [((bits >> (n//3)) & 1) if n % 3 == 2 else 0 for n in range(limit+1)]


def ternary(limit):
    coefficients = [0] * (limit+1)
    for x in range(1, isqrt(8*limit)+1, 2):
        if x % 3 == 0:
            continue
        for y in range(1, isqrt((8*limit-x*x)//12)+1, 2):
            N = x*x + 12*y*y
            for u in range(1, isqrt((8*limit-N)//3)+1, 2):
                if u % 3:
                    coefficients[(N+3*u*u)//8] ^= 1
    return coefficients


def hecke(coefficients, n, r):
    assert n % 3
    common = gcd(n, r)
    return sum(coefficients[n*r//(d*d)] for d in range(1, common+1, 2)
               if common % d == 0) % 2


def vector(coefficients, n):
    assert n % 3 == 1
    assert len(coefficients) > n*STURM
    assert all(hecke(coefficients, n, r) == 0 for r in range(1, STURM+1)
               if r % 3 != 2)
    return sum(hecke(coefficients, n, r) << j for j, r in enumerate(OUTPUT_INDICES))


def coefficient_control(coefficients):
    tiny = ternary(STURM*19)
    assert coefficients[:len(tiny)] == tiny
    vectors = [vector(tiny, n) for n in SPLIT_INDICES]
    assert vectors == [47, 17, 62, 0, 47, 0, 62]
    # In characteristic two, U_2^4 = T_16 = T_4^2.
    assert all(hecke(tiny, 16, r) == 0 for r in range(1, STURM+1))
    f = euler_product(STURM, (6, 18)) << 1
    for r in range(1, STURM+1):
        predicted = 0 if r % 2 else (f >> (r//2)) & 1
        assert hecke(tiny, 4, r) == predicted
    print("Sturm vectors", vectors, "direct coefficients", len(tiny)-1)


def split_control(coefficients, limit):
    f = euler_product(limit, (6, 18)) << 1
    counts = [0, 0]
    strict = []
    for p in primes_through(limit):
        if p % 3 != 1:
            continue
        b, = [b for b in range(1, isqrt(p//3)+1)
              if isqrt(p-3*b*b)**2 == p-3*b*b]
        a = int(b % 3 != 0)
        assert a == ((f >> p) & 1) == (pow(2, (p-1)//3, p) != 1)
        Tp = vector(coefficients, p)
        assert (Tp ^ (47*a)) in (0, 17)
        counts[a] += 1
        if p % 144 == 37:
            strict.append((p, a))
    print("split primes by scalar", counts, "p=37 mod144", strict)


def raw_and_primitive(A, p):
    odd_squares = {x*x for x in range(1, isqrt(A)+1, 2)}
    marks = []
    for u in range(1, isqrt((A-1)//3)+1, 2):
        if u % 3 == 0:
            continue
        N = A-3*u*u
        if sum(N-12*y*y in odd_squares for y in range(1, isqrt(N//12)+1, 2)) % 2:
            marks.append(u)
    return len(marks) % 2, sum(u % p != 0 for u in marks) % 2


def auxiliary_control(coefficients):
    assert vector(coefficients, 7**3) == vector(coefficients, 7)
    assert vector(coefficients, 31**2) == vector(coefficients, 1)
    for q, exponent, C, root in ((7, 3, 2, 9), (31, 2, 1, 293)):
        assert (3*root*root + C) % (q*q) == 0
        for m in (2, 5, 11):
            upper, _ = raw_and_primitive(8*m*q**exponent, q)
            lower, _ = raw_and_primitive(8*m*q**(exponent-2), q)
            assert upper == lower
    Q = 16_777_291
    assert Q > 2**24 and all(Q % r for r in primes_through(isqrt(Q)))
    assert Q == 4096**2 + 3*5**2 and Q % 24 == 19
    root = 5*pow(4096, -1, Q) % Q
    assert (1+3*root*root) % Q == 0
    assert pow(2, (Q-1)//3, Q) != 1
    print("auxiliary Q, root, Q^3 bits", Q, root, (Q**3).bit_length())


def direct_control(coefficients):
    for p in primes_through(181):
        if p % 24 != 13:
            continue
        m = (p+3)//8
        scalar = int(pow(2, (p-1)//3, p) != 1)
        a = coefficients[m]
        lower, _ = raw_and_primitive(8*m, p)
        assert lower == a
        for e in range(1, 4 if p == 13 else 2):
            A = p**(2*e) * (p+3)
            raw, primitive = raw_and_primitive(A, p)
            assert raw == a * (1 ^ (scalar * (e == 1)))
            assert primitive == (1 ^ lower ^ raw)
            print("p, exponent, A, lower, raw, primitive", p, 2*e, A, lower, raw, primitive)
            lower = raw


if __name__ == "__main__":
    limit = 1024
    coefficients = eta(STURM*limit)
    coefficient_control(coefficients)
    split_control(coefficients, limit)
    auxiliary_control(coefficients)
    direct_control(coefficients)
