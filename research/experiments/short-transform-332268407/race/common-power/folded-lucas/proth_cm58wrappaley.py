"""Check the modular Jacobi convolution identities and their precision limits."""

from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def high_precision():
    def label(i):
        return 1+(29*(3073+6*i)**2 << 125)

    composite = label(6_123_896)
    prime = label(6_138_463)
    factors = (40_961, 557_057, 72997506231664763497422044328369315844120577)
    assert prod(factors) == composite
    assert all(fmpz(p).is_prime() for p in (*factors, prime))
    assert [valuation(p-1) for p in factors] == [13, 15, 13]
    assert composite.bit_length() == prime.bit_length() == 181
    for n in (composite, prime):
        assert n % 24 == 17 and valuation(n-1) == 125
        assert (pow(3, (n-1)//2, n) == n-1) == (n == prime)
    for a in range(1, 54):
        assert gcd(a, composite*prime) == 1
        assert fmpz(a).jacobi(composite) == fmpz(a).jacobi(prime)
    value = prod(p-2 for p in factors)
    assert valuation(value-(prime-2)) == 27
    print("181 bits, U*U at 1 modulo 2^28, composite and prime",
          value % 2**28, (prime-2) % 2**28)
    # The auxiliary polynomial check includes both signs and zero at 1.
    tests = 0
    for constant in (-1, 0, 1):
        for linear in range(-8, 9):
            for quadratic in range(-8, 9):
                def f(p):
                    u = p-1
                    return constant+u*(linear+u*(quadratic+u))

                assert (prod(f(p) for p in factors)-f(prime)) % 2**27 == 0
                tests += 1
    print("Taylor congruences and matching small Jacobi symbols", tests, 53)


def convolution(a, b, modulus):
    n = len(a)
    product = nmod_poly(a, modulus)*nmod_poly(b, modulus)
    return [(int(product[i])+int(product[i+n])) % modulus for i in range(n)]


def field_step(coeffs, sign, u, v, w):
    """Pointwise square plus a convolution with a dilated state at p=1."""
    a, b, c = coeffs
    return (a*a+a*u,
            b*b+c*c+a*v+b*u-b*v-sign*c*w,
            2*b*c+a*w+sign*c*u-b*w-sign*c*v)


def direct(factors, k):
    n = prod(factors)
    assert all(fmpz(p).is_prime() for p in factors)
    assert min(valuation(p-1) for p in factors) == k
    assert valuation(n-1) >= 2*k+2 and n % 24 == 17
    low, scalar = 1 << k, 1 << (2*k+1)
    modulus = 2*scalar
    chi = [int(fmpz(i).jacobi(n)) for i in range(n)]
    unit = [int(gcd(i, n) == 1) for i in range(n)]
    assert sum(chi) == 0 and sum(unit) % scalar == 0
    cc = convolution(chi, chi, modulus)
    uc = convolution(unit, chi, modulus)
    uu = convolution(unit, unit, modulus)
    for i in range(n):
        precision = scalar if unit[i] or i == 0 else low
        assert (cc[i]+unit[i]) % precision == 0
        assert (uc[i]+chi[i]) % precision == 0
        assert (uu[i]+unit[i]) % precision == 0
    assert (uu[1]+1) % modulus == scalar
    assert any((cc[p]+unit[p]) % (2*low) for p in factors)
    # Derive all composite states from full arrays. The comparison uses only
    # prime-field rules, independent of the local product formula.
    coeffs = (3, 5, 2)
    state = [3*int(i == 0)+5*u+2*x for i, (u, x) in enumerate(zip(unit, chi))]
    for j, scale in enumerate((2, 3, 4, 3, 2), start=1):
        u, v, w = j, 2*j+1, 3-j
        kernel = [u*int(i == 0)+v*t+w*x for i, (t, x) in enumerate(zip(unit, chi))]
        dilated = [state[scale*i % n] for i in range(n)]
        mixed = convolution(dilated, kernel, modulus)
        state = [(x*x+y) % modulus for x, y in zip(state, mixed)]
        a, b, c = field_step(coeffs, chi[scale], u, v, w)
        coeffs = a % modulus, b % modulus, c % modulus
        for i, x in enumerate(state):
            precision = scalar if unit[i] or i == 0 else low
            assert (x-a*int(i == 0)-b*unit[i]-c*chi[i]) % precision == 0
    print("n, k, scalar bits, array checks, U*U at 1", n, k, 2*k+1, n*8, uu[1])


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    high_precision()
    direct((5, 13, 193), 2)
    direct((17, 41, 137), 3)
    print("CPU", process_time()-start)
