"""Check the first subset band and three shared Proth divisor screens."""

from fractions import Fraction
from math import comb

from flint import fmpz

from proth_cm58wrapfirst import cyclic


def binary_marker(a, b, q):
    """Return the exact marker over F_2[u], packing powers of u into bits."""
    end = 1 << b
    marker = [0]*(end+1)
    for k in range((1 << a)+1, end+1):
        band = (k-1).bit_length()-a-1
        marker[k] = 1 << (q*band+k % q)
    numerator = [0]*(end+q+2)
    for k, weight in enumerate(marker):
        for offset in (0, q):
            numerator[k+offset] ^= weight
            numerator[k+offset+1] ^= weight << 1
    sparse = [0]*len(numerator)
    for j in range(a, b):
        for start in ((1 << j)+1, (1 << (j+1))+1):
            residue = start % q
            unit = 1 << (q*(j-a))
            sparse[start] ^= unit << residue
            sparse[start+q] ^= unit << residue
            sparse[start+q-residue] ^= unit ^ (unit << q)
    assert numerator == sparse
    return marker


def subset_differences(n, limit):
    # cyclic() counts subsets of 1,...,n-1. Include the zero element by Pascal.
    gaps = cyclic(n, limit)
    return [1]+[(-1)**k*(gaps[k-1]-gaps[k]) for k in range(1, limit+1)]


def check():
    a, b = 1, 5
    limit = 1 << b
    inputs = sorted(set(range(33, 128, 2)) | {129, 169, 193, 225, 243, 257, 289, 391})
    markers = {q: binary_marker(a, b, q) for q in (3, 7, 17, 31)}
    lambert = [[0]*(b-a) for _ in range(max(inputs)+1)]
    for d in range((1 << a)+1, limit+1):
        band = (d-1).bit_length()-a-1
        for n in range(d, len(lambert), d):
            lambert[n][band] += 1
    repeated = transfers = composites = 0
    for n in inputs:
        assert limit < n < limit**2
        terms = subset_differences(n, limit)
        bands = [sum(terms[(1 << j)+1:(1 << (j+1))+1]) for j in range(a, b)]
        factors = fmpz(n).factor()
        repeated += any(e > 1 for _, e in factors)
        primes = [int(p) for p, _ in factors]
        divisors = [d for d in range(3, limit+1, 2) if n % d == 0]
        for k in range(1, limit+1):
            trace = sum((int(fmpz(d).euler_phi())-int(fmpz(d).moebius_mu()))*
                        comb(n//d, k//d) for d in divisors if k % d == 0)
            assert n*terms[k] == trace
            if (n-1) % (2*limit) == 0:
                parity = 0
                for d in divisors:
                    if k % d == 0 and fmpz(d).moebius_mu():
                        mask = pow(d, -1, 2*limit)
                        parity ^= int((k//d) & ~mask == 0)
                assert terms[k] % 2 == parity
                transfers += 1
        if primes == [n]:
            assert not any(terms[1:]) and not any(lambert[n])
            continue
        composites += 1
        least = min(primes)
        band = (least-1).bit_length()-a-1
        stop = 1 << (a+band+1)
        assert all(terms[k] == int(k in primes) for k in range(1, stop+1))
        assert bands[:band+1] == lambert[n][:band+1] and bands[band] > 0
        assert sum(lambert[n]) == len(divisors)
        for coefficients in (bands, lambert[n]):
            roots = 0
            for alpha in range(257):
                value = sum(c*pow(alpha, j, 257) for j, c in enumerate(coefficients))
                roots += value % 257 == 0
            assert roots <= b-a-1
        for q, marker in markers.items():
            polynomial = 0
            for k, value in enumerate(terms):
                if value % 2:
                    polynomial ^= marker[k]
            isolated = all((p-least) % q for p in primes if least < p <= stop)
            if isolated:
                assert polynomial & marker[least]
            if n == 391 and q == 3:
                assert not isolated and not polynomial
    print(len(inputs), "inputs,", composites, "composites,", repeated, "repeated,",
          len(inputs)*limit, "trace checks,", transfers, "Lucas transfers")


def budget():
    m, a, b, size = 332192807, 34, 166096418, 4798678
    bound = (m+27)//a
    field = (1 << 127)-1
    assert fmpz(field).is_prime() and bound < field
    x = 1 << 128
    assert 2*b > m+28 and b < m
    assert 3*(x-129-128*(1 << 64))-2*x > 3*x//4
    collisions = Fraction(4*128, 127*x)
    odd = size*Fraction(b-a-1, field)
    binary = size*((m+28)*collisions+Fraction((b-a)*x, 1 << 256))
    plain = size*bound*collisions
    assert odd < Fraction(1, 1 << 77)
    assert binary < Fraction(1, 1 << 75)
    assert plain < Fraction(1, 1 << 80)
    print("bands", b-a, "binary numerator terms <=", 3*(b-a+1))
    print("batch error bounds, odd / binary / plain", float(odd), float(binary), float(plain))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
    budget()
