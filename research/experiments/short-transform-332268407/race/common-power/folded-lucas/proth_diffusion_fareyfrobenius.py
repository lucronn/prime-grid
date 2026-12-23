"""Powered Lucas cyclotomic returns, Frobenius lifts and the raw-quotient jet barrier."""

from math import gcd
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly, nmod_poly

from proth_diffusion_fareypool import FIRST, U


M = 2*U+1
LIMIT = 2**20
PENDING = 16_670_169
PAIRS = ((1, 37), (1, -1), (1, 0), (0, 1), (2, 1), (3, 3), (5, 7))


def atom(n, j, P, Q, modulus):
    """Evaluate the homogeneous polynomial, inflating repeated prime factors in the arguments."""
    base = 755 if n == 5*151**2 else n
    exponent = n**j//base

    def mul(x, y):
        a, b = x
        c, d = y
        return (a*c-Q*b*d) % modulus, (a*d+b*c+P*b*d) % modulus

    def power(x):
        out = (1, 0)
        for bit in bin(exponent)[2:]:
            out = mul(out, out)
            if bit == "1":
                out = mul(out, x)
        return out

    A = power((0, 1))
    B = power((P, -1))
    coeffs = list(map(int, fmpz_poly.cyclotomic(base).coeffs()))
    total = (coeffs[-1], 0)
    tail = (1, 0)
    for c in reversed(coeffs[:-1]):
        tail = mul(tail, B)
        x, y = mul(total, A)
        total = (x+c*tail[0]) % modulus, (y+c*tail[1]) % modulus
    assert total[1] == 0
    return total[0]


def order(p, P, Q):
    """First zero of U_k in a nondegenerate residue field."""
    if Q % p == 0 or (P*P-4*Q) % p == 0:
        return 0
    a, b = 0, 1
    for k in range(1, p+2):
        if b == 0:
            return k
        a, b = b, (P*b-Q*a) % p
    raise AssertionError("Order bound exceeded")


def controls():
    residues = powers = main = exceptions = 0
    for n in [i for i in range(5, 384, 2) if i % 3]+[755, 5*151**2]:
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        prime = len(factors) == 1 and factors[0][1] == 1
        for j in (1, 2, 3):
            N = n**j
            for P, Q in PAIRS:
                if gcd(n, gcd(P, Q)) > 1 or n > 755 and (P, Q) != PAIRS[0]:
                    continue
                value = atom(n, j, P, Q, 12*N)
                if len(factors) > 1:
                    for p, e in factors:
                        m = n//p**e
                        if order(p, P, Q) == m**j:
                            assert value % p == 0 and p == max(q for q, _ in factors)
                            assert (p-1) % (m**j) == 0 or (p+1) % (m**j) == 0
                            assert (n-m) % (m**(j+1)) == 0 or (n+m) % (m**(j+1)) == 0
                            assert gcd(value-1, N) == m**j
                            exceptions += 1
                        else:
                            assert (value-1) % p**(e*j) == 0
                        residues += 1
                if (P, Q) == PAIRS[0]:
                    sign = -1 if len(factors) == 1 and factors[0][0] % 3 == 2 else 1
                    assert value % 12 == sign % 12
                    if n % 3 == 2 and (prime or len(factors) > 1):
                        if prime:
                            assert (value+1) % N == 0
                            powers += 1
                        assert (gcd(value-1, N) == 1) == prime
                        if n % 8 == 1:
                            assert fmpz(value-1).jacobi(n) == int(prime)
                        main += 1
                    if n == 755:
                        print("Index 755, j, atom mod N, gcd with atom-1", j, value % N, gcd(value-1, N))
    print("Composite local residues, exceptions, prime lifts, signed checks",
          residues, exceptions, powers, main)


def jet(index, length):
    """U_index(1+T,37) by truncated Lucas doubling in the polynomial ring mod 4."""
    P = nmod_poly([1, 1], 4)
    a = nmod_poly([], 4)
    b = nmod_poly([1], 4)
    for bit in bin(index)[2:]:
        even = (a*(2*b-P*a)).truncate(length)
        odd = (b*b-37*a*a).truncate(length)
        if bit == "0":
            a, b = even, odd
        else:
            a, b = odd, (P*odd-37*even).truncate(length)
    return a


def sharpness():
    for u in range(1, 5):
        D = 1 << (2*u+3)
        labels = [1+58*((FIRST+6*i) << u)**2 for i in range(96)]
        prime = next(n for n in labels if fmpz(n).is_prime())
        composite = next(n for n in labels if (n-prime) % (4*D) == 2*D and len(fmpz(n).factor()) > 1)
        for j in (1, 2, 3):
            difference = jet(prime**j, D+1)-jet(composite**j, D+1)
            assert not difference.truncate(D)
            assert difference[D] == 2*(j % 2)
        print("u, prime, composite, first distinguishing degree", u, prime, composite, D)


def estimates():
    assert M+63 == 332_192_870
    j = 16_609_643
    assert 20*(j+1) >= M+63 > 20*j
    for t in (1, 2, 3, 4):
        total = 2*(1+arb(2)/LIMIT)/(t*LIMIT**t)
        expected = 2*PENDING*total.expm1()
        print("All primitive pairs from j onward, modeled exceptional count", t, expected.str(12))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    controls()
    sharpness()
    estimates()
    print("CPU seconds", round(process_time()-start, 4))
