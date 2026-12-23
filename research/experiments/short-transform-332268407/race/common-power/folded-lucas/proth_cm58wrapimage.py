"""Quotient sizes for normalized radix arithmetic and sign-preserving power maps."""

from itertools import product
from math import comb, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from proth_cm58wrapradix import FIRST, M, N, parameters, streaming_step


def linear(poly, c):
    """Reduce modulo X^2+C."""
    a, b = 0, 0
    for coeff in reversed(poly):
        a, b = coeff-c*b, a
    return a, b


def rings():
    m = 35
    ids = (1, 2, 7, 372)
    c, length, poly = parameters(m, ids)
    a, b = linear(poly, c)
    labels = [1+c*(FIRST+6*i)**2 for i in ids]
    h = prod(labels)
    assert a*a+c*b*b == h and gcd(b, h) == 1
    assert labels[-1] % 31**2 == 0
    x = -a*pow(b, -1, h) % h
    assert (x*x+c) % h == 0
    for i, n in zip(ids, labels, strict=True):
        assert (x*(FIRST+6*i)-1) % n == 0

    # Each label is small enough to factor independently in this control.
    choices = [tuple(int(p)**j for j in range(e+1))
               for n in labels for p, e in fmpz(n).factor()]
    divisors = {prod(parts) for parts in product(*choices)}
    assert len(divisors) == prod(map(len, choices))
    divisors.remove(1)
    state = [3]
    pairs = []
    for _ in range(m-1):
        state = streaming_step(state, c, length, poly)
        pairs.append(linear(state, c))

    for d in divisors:
        root = x % d
        scale = pow(root, -length, d)
        value = 3*scale % d
        for constant, slope in pairs:
            value = value*value % d
            assert (constant+slope*root)*scale % d == value

    hits = []
    for i, n in zip(ids, labels, strict=True):
        final = (pairs[-1][0]+pairs[-1][1]*x)*pow(x, -length, n) % n
        residue = pow(final, (n-1) >> m, n)
        prime = bool(fmpz(n).is_prime())
        assert gcd(residue+1, n) == (n if prime else 1)
        if prime:
            hits.append(i)
    print("Indices, product bits, quotient moduli, comparisons, primes",
          ids, h.bit_length(), len(divisors), len(divisors)*len(pairs), hits)

    # Two labels sharing 31 illustrate the need for the coprime assumption.
    c, _, poly = parameters(m, [0, 9])
    a, b = linear(poly, c)
    assert gcd(a, b) == 31
    print("Overlapping case, first Smith invariant", gcd(a, b))


def valuation_two(n):
    return (n & -n).bit_length()-1


def odd_fields():
    tests = factors = 0
    for p in (3, 5, 7, 11, 17, 29, 31, 61, 127, 257):
        for m in range(2, 10):
            d = 1
            if m > valuation_two(p-1):
                d = 1 << max(1, m+1-valuation_two(p*p-1))
            half = 1 << (m-1)
            poly = nmod_poly([1]+[0]*(half-1)+[1], p)
            parts = poly.factor()[1]
            assert len(parts)*d == half
            assert all(f.degree() == d and e == 1 for f, e in parts)
            assert pow(p, d, 2*half) == 1
            assert d == 1 or pow(p, d//2, 2*half) != 1
            tests += 1
            factors += len(parts)
    print("Odd-characteristic polynomials, irreducible factors", tests, factors)


def dyadic():
    for m in range(2, 11):
        half = 1 << (m-1)
        # In (Z/4)[Z]/(2Z, Z^half-2), only the constant uses two bits.
        # The two binomial powers have no terms past degree 2*half.
        for exponent, sign in ((half, 3), (2*half, 1)):
            constant = (1+2*comb(exponent, half)) % 4
            assert constant == sign
            assert all(comb(exponent, j) % 2 == 0 for j in range(1, half))
        # A cyclic group embedding with a different image of the involution.
        modulus = 1 << (m+2)
        involution = pow(5, half, modulus)
        assert involution == 1+(1 << (m+1)) and involution != modulus-1
        assert involution**2 % modulus == 1
    print("Dyadic scalar and cyclic checks through M", m)


def thresholds():
    ratio = (100_000_000*arb(10).log()-M*arb(2).log()).exp()
    assert 5 < ratio < 6
    witnesses = (3, 97, 5, 3, 7)
    for h, p in enumerate(witnesses, 1):
        assert fmpz(p).is_prime() and (1+h*pow(2, M, p)) % p == 0
    assert N*(M+28) > 464*8*10**12
    print("Threshold ratio, divisors", ratio, witnesses)
    print("Bit bounds, proper extensions and exponent for 64-bit base", 2*M-4, M-64)
    print("Current label count, lower bound on product bits", N, N*(M+28))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    rings()
    odd_fields()
    dyadic()
    thresholds()
    print("CPU", process_time()-started)
