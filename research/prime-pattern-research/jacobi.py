"""Construct and challenge negacyclic sum-of-squares certificates."""

from math import gcd, isqrt
from time import process_time

import numpy as np

from digit_sieve import M
from structure import primes_through


def squares(p):
    # Quadratic character including zero, computed by marking the squares.
    chi = [-1] * p
    chi[0] = 0
    for i in range(1, (p+1)//2):
        chi[i*i % p] = 1
    return chi


def jacobi_sum(p, d, primes):
    factors = [q for q in primes if (p-1) % q == 0]
    assert all(q <= 2*d for q in factors)
    g = next(a for a in range(2, p) if all(pow(a, (p-1)//q, p) != 1 for q in factors))
    chi = squares(p)
    coeff = [0] * d
    value = 1
    for j in range(p-1):
        coeff[j % d] += (-1 if j & d else 1) * chi[1-value]
        value = value * g % p
    assert value == 1
    return coeff, g


def square_field_sum(q, d, primes):
    """The out-of-interval controls use F_q[i], i^2=-1 and q=3 mod 4."""
    assert q % 4 == 3 and q == d-1
    order = q*q-1
    factors = [p for p in primes if order % p == 0]

    def power(a, b, exponent):
        x, y = 1, 0
        for bit in bin(exponent)[2:]:
            x, y = (x*x-y*y) % q, 2*x*y % q
            if bit == "1":
                x, y = (x*a-y*b) % q, (x*b+y*a) % q
        return x, y

    a, b = next((a, b) for b in range(1, q) for a in range(q)
                if all(power(a, b, order//p) != (1, 0) for p in factors))
    chi = squares(q)
    coeff = [0] * d
    x, y = 1, 0
    for j in range(order):
        norm = ((1-x)**2 + y*y) % q
        coeff[j % d] += (-1 if j & d else 1) * chi[norm]
        x, y = (x*a-y*b) % q, (x*b+y*a) % q
    assert (x, y) == (1, 0)
    return coeff, (a, b)


def verify_product(coeff, n):
    d = len(coeff)
    values = np.array(coeff, dtype=np.int64)
    assert sum(map(abs, coeff))**2 < 1 << 62
    reciprocal = np.r_[values[0], -values[:0:-1]]
    result = np.convolve(values, reciprocal)
    result[:d-1] -= result[d:]
    assert result[0] == n and not result[1:d].any()
    return sum((-1 if i & 1 else 1) * a*a for i, a in enumerate(coeff))


def modular_rank(coeff, a, p):
    work = np.array(coeff, dtype=np.int64).reshape(-1, a) % p
    assert p*p < 1 << 62
    rank = 0
    for j in range(a):
        nonzero = np.flatnonzero(work[rank:, j])
        if not len(nonzero):
            continue
        i = rank + nonzero[0]
        work[[rank, i]] = work[[i, rank]]
        row = work[rank] * pow(int(work[rank, j]), -1, p) % p
        rest = work[rank+1:]
        rest[:] = (rest - rest[:, j, None] * row) % p
        rank += 1
    return rank


def prime_control(m, p, primes):
    d = 1 << (m-1)
    coeff, g = jacobi_sum(p, d, primes)
    alternating = verify_product(coeff, p)
    assert gcd(alternating, p) == 1
    assert all(coeff[d-j] == (-1 if j % 2 == 0 else 1) * coeff[j] for j in range(1, d))
    omega = pow(g, (p-1)//(2*d), p)
    assert pow(omega, d, p) == p-1
    for j in range(1, 2*d, 2):
        x = pow(omega, j, p)
        residue = 0
        for v in reversed(coeff):
            residue = (residue*x + v) % p
        assert (residue == 0) == (j < d)
    support = sum(c != 0 for c in coeff)
    assert support > d//2
    a = 1 << ((m-1)//2)
    b = d//a
    rank = modular_rank(coeff, a, p)
    assert rank > a//2 or b*(a//2-rank+1) <= rank*(a-rank)
    print("m, p, generator, T, support/d, rank/a:",
          m, p, g, alternating, f"{support}/{d}", f"{rank}/{a}")


def square_sum(n):
    for a in range(1, isqrt(n)+1):
        b = isqrt(n-a*a)
        if b and a*a+b*b == n:
            return a, b
    return None


def controls():
    primes = primes_through(1 << 10)
    weak = None
    composites = small_factors = positives = 0
    for m in range(5, 11):
        order = 1 << m
        d = order//2
        proved = []
        for k in range(d+1, order, 2):
            n = k*order + 1
            factors = [p for p in primes if p*p <= n and n % p == 0]
            if not factors:
                proved.append(n)
                continue
            composites += 1
            for p in factors:
                small_factors += 1
                residue = p
                for _ in range(m):
                    if residue == 1 + d:
                        break
                    residue = residue**2 % order
                else:
                    raise ArithmeticError(f"small factor {p} avoids the required involution")
            if weak is None and (pair := square_sum(n)):
                coeff = [0] * d
                coeff[0], coeff[d//2] = pair
                assert verify_product(coeff, n) == n
                weak = (m, k, n, factors[0], pair)
        positives += len(proved)
        for p in sorted({proved[0], proved[-1]}):
            prime_control(m, p, primes)
    print("Full small intervals: primes, composites, small factor incidences:",
          positives, composites, small_factors)
    print("Composite with product alone (m,k,N,factor,pair):", weak)
    for q in (31, 127):
        assert q in primes
        coeff, g = square_field_sum(q, q+1, primes)
        t = verify_product(coeff, q*q)
        print("Outside interval q, q^2, generator, T, gcd:", q, q*q, g, t, gcd(t, q*q))


def target():
    half = (M-1)//2
    assert M % 2 == 0
    # d = 2a^2. With r <= 3a/8 the determinant bound would require
    # 1 - 3*(3/8) + (3/8)^2 <= 0.
    assert 64 - 3*3*8 + 3**2 > 0
    assert 320_000_000_000 * 8 * 86400 * 366 < 1 << 67
    print("Support > 2^", M-2, "rank > 2^", half-2)


if __name__ == "__main__":
    start = process_time()
    controls()
    target()
    print("CPU seconds:", process_time() - start)
