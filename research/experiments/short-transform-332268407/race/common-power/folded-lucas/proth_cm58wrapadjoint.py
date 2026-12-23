"""Exact periods, determinant tests and numerical checks for the adjoint chirp."""

from collections import Counter
from itertools import combinations
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz, fmpz_poly
import numpy as np


def factors(n):
    return [(int(p), e) for p, e in fmpz(n).factor()]


def divisors(n):
    out = [1]
    for p, e in factors(n):
        out = [d*p**i for d in out for i in range(e+1)]
    return sorted(out)


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def matmul(left, right, n):
    a, b, c, d = left
    e, f, g, h = right
    return ((a*e+b*g) % n, (a*f+b*h) % n, (c*e+d*g) % n, (c*f+d*h) % n)


def power(w, exponent, n):
    out = (1, 0, 0, 1)
    step = (0, 1, n-1, w % n)
    for bit in bin(exponent)[2:]:
        out = matmul(out, out, n)
        if bit == "1":
            out = matmul(out, step, n)
    return out


def period(w, n):
    if n == 1:
        return 1
    disc = w*w-4
    assert gcd(n, disc) == 1
    h = lcm(*(p**(e-1)*(p-int(fmpz(disc).jacobi(p))) for p, e in factors(n)))
    identity = (1, 0, 0, 1)
    assert power(w, h, n) == identity
    for q, _ in factors(h):
        while h % q == 0 and power(w, h//q, n) == identity:
            h //= q
    return h


def predicted(w, n):
    counts = Counter()
    for d in divisors(n):
        h = period(w, d)
        size = prod(p**(2*e-2)*(p*p-1) for p, e in factors(d))
        assert size % h == 0
        if d > 1:
            phi = prod(p**(e-1)*(p-1) for p, e in factors(d))
            assert size//h >= phi and (size//h) % 2 == 0
        counts[h] += size//h
    return counts


def enumerate_cycles(w, n):
    seen = bytearray(n*n)
    counts = Counter()
    for start in range(n*n):
        if seen[start]:
            continue
        point, length = start, 0
        while not seen[point]:
            seen[point] = 1
            length += 1
            a, b = divmod(point, n)
            point = b*n+(w*b-a) % n
        assert point == start
        counts[length] += 1
    return counts


def dense(w, n, counts):
    r = np.arange(n, dtype=np.int64)
    half = (n+1)//2
    phase = np.exp(2j*np.pi*r/n)
    w %= n
    matrix = phase[(w*half*r[:, None]**2-r[:, None]*r) % n]/np.sqrt(n)
    for a, b in ((1, 0), (0, 1), (3, 2), (n//2, n-1)):
        # U W(a,b) and W(b, wb-a) U, using row and column indexing.
        lhs = matrix[:, (r+a) % n]*phase[(b*(r+a*half)) % n]
        rhs = matrix[(r-b) % n, :]*phase[((w*b-a)*(r-b*half)) % n, None]
        assert np.max(abs(lhs-rhs)) < 1e-12
    eigen = np.linalg.eigvals(matrix)
    err = 0.
    for t in range(1, max(counts)+1):
        fixed = sum(h*m for h, m in counts.items() if t % h == 0)
        err = max(err, abs(abs((eigen**t).sum())**2-fixed)/(fixed+1))
    assert err < 1e-7
    return err


def binary_gcd(a, b):
    while b:
        if a.bit_length() < b.bit_length():
            a, b = b, a
        else:
            a ^= b << (a.bit_length()-b.bit_length())
    return a


def nullity(bits, h):
    """Binary elimination on a cyclic permutation polynomial."""
    mask = (1 << h)-1
    while bits > mask:
        bits = (bits & mask) ^ (bits >> h)
    pivots = {}
    for _ in range(h):
        row = bits
        while row:
            index = row.bit_length()
            if index not in pivots:
                pivots[index] = row
                break
            row ^= pivots[index]
        bits = ((bits << 1) & mask) | (bits >> (h-1))
    return h-len(pivots)


def determinant_checks(counts, n):
    h = max(counts)
    order2 = h & -h
    odd = h//order2
    motifs = {d: fmpz_poly([-1]+[0]*(d-1)+[1]) for d in counts}
    phi = prod(p**(e-1)*(p-1) for p, e in factors(n))
    bits = 1
    for j in range(order2+2):
        assert nullity(bits, h) == min(j, order2)
        bits ^= bits << 1
    for bits in range(1, 64):
        coeff = [int(x) for x in reversed(bin(bits)[2:])]
        poly = fmpz_poly(coeff)
        block = {d: int(g.resultant(poly)) for d, g in motifs.items()}
        even = binary_gcd(bits, (1 << odd)+1) > 1
        assert even == (nullity(bits, h) > 0)
        assert even == any(x % 2 == 0 for x in block.values())
        if even and all(block.values()):
            assert sum(m*valuation(block[d]) for d, m in counts.items()) >= phi
        if not even:
            assert prod(pow(block[d], m, 8) for d, m in counts.items()) % 8 == sum(coeff) % 8
        if bits == 7:
            assert all(x == (0 if d % 3 == 0 else 3) for d, x in block.items())
    return h, order2


def small():
    checks = 0
    for n in (17, 41, 65, 89, 161, 425):
        for numerator in (-2, 10):
            w = numerator*pow(3, -1, n) % n
            counts = enumerate_cycles(w, n)
            assert counts == predicted(w, n)
            h, order2 = determinant_checks(counts, n)
            err = dense(w, n, counts)
            checks += h
            print("n, numerator, period, 2-part, cycles, max scaled error",
                  n, numerator, h, order2, sum(counts.values()), err)
    print("Dense traces", checks)


def pooled():
    m = 13
    ss = (1, 7, 13)
    labels = [1+(29*s*s << m) for s in ss]
    assert all(gcd(a, b) == 1 for a, b in combinations(labels, 2))
    primes = [bool(fmpz(n).is_prime()) for n in labels]
    assert primes == [False, False, True]
    for numerator in (-2, 10):
        periods = []
        for n, prime in zip(labels, primes):
            w = numerator*pow(3, -1, n) % n
            h = period(w, n)
            assert (valuation(h) == m) == prime
            assert h % 3 or not prime
            periods.append(h)
        for subset in range(1, 8):
            chosen = [i for i in range(3) if subset & (1 << i)]
            n = prod(labels[i] for i in chosen)
            w = numerator*pow(3, -1, n) % n
            h = period(w, n)
            assert h == lcm(*(periods[i] for i in chosen))
            assert (valuation(h) == m) == any(primes[i] for i in chosen)
            # The large singularity probe tested via a polynomial resultant
            # identity on the exponents. No dense pooled matrix is built.
            half = 1 << (m-1)
            assert (h//gcd(half, h) % 2 == 0) == bool(subset & 4)
            large_odd = lcm(*(29*ss[i]**2 for i in chosen))
            a, b, c, d = power(w, large_odd*half, n)
            recovered = gcd(n, (a+1)*(d+1)-b*c)
            assert recovered == prod(labels[i] for i in chosen if primes[i])
        print("Pooled numerator, periods, verified subsets", numerator, periods, 7)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small()
    pooled()
    print("CPU", process_time()-start)
