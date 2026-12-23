"""Exact first quotient projections at the actual base-five test exponents."""
from hashlib import sha256
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz, remove, invert

from grid_eisenstein_slice import P, LAST, WIDTH
from grid_eisenstein_window import MODULUS, RADIX


def series(z, start, stop):
    """Exact z^length, product of indices and numerator of sum z^(i-start)/i."""
    if stop-start == 1:
        return z, mpz(start), mpz(1)
    mid = (start+stop)//2
    left, a, u = series(z, start, mid)
    right, b, v = series(z, mid, stop)
    return left*right, a*b, u*b + left*a*v


def ternary(width, z):
    """log(-5)/3 via log(1-6)/3 or log(1+24)/6 in the 3-adics."""
    assert z in (6, -24) and 1 <= width <= LAST-P
    _, denominator, numerator = series(mpz(z), 1, width+33)
    denominator *= 3 if z == 6 else 6
    numerator *= -z
    unit, valuation = remove(denominator, 3)
    reduced, rem = divmod(numerator, mpz(3)**valuation)
    assert not rem
    modulus = mpz(3)**width
    return reduced*invert(unit, modulus) % modulus


def normalized(binary_digits, ternary_digits):
    """The common suffix of (5^(4^J 3^k)-1)/(4^J 3^(k+1))."""
    two = mpz(1) << binary_digits
    three = mpz(3)**ternary_digits
    binary = ((pow(mpz(5), two, two*two)-1)//two)*invert(3, two) % two
    residue = ternary(ternary_digits, 6)
    assert residue == ternary(ternary_digits, -24)
    return residue + three*((binary-residue)*invert(three, two) % two)


def controls():
    labels = hits = 0
    for jmax in (3, 5, 7, 11, 16):
        for p in (2*jmax+1, 2*jmax+3, 2*jmax+9):
            u, v = 2*jmax, p-1
            mu = normalized(u, v)
            modulus = (1 << u)*3**v
            for k in (p-1, p):
                exponent = 4**jmax*3**k
                assert (pow(5, exponent, 3*exponent*modulus)-1)//(3*exponent) == mu
            for j in range(1, jmax+1):
                n = 1+4**j*3**p
                exponent = 4**jmax*3**(p-1)
                start = pow(5, exponent, n)
                end = pow(start, 3, n)
                prime = bool(fmpz(n).is_prime())
                assert (start != 1 and end == 1) == prime
                hits += prime
                labels += 1
    print("Small controls and prime transitions", labels, hits)
    assert hits > 0


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    start = process_time()
    width = LAST-P
    mu = normalized(64, width)
    print("Ternary and binary suffix, bits", (mpz(3)**width << 64).bit_length())
    assert mu % 3 and mu % 8 == 4
    expected = {
        P-1: "4eb44b15cc554ae32c7eca8b3d3546fee82da1502b6b9d6e04ee135a74bb2d53",
        LAST: "e56bff25efda52aa7c162615db966a5cf1e15bba1e209a4fb27a437e43ab29af",
    }
    for k, digest in expected.items():
        projected = (RADIX*mu*mpz(3)**(k+1-P) << (2*WIDTH)) % MODULUS
        packed = projected.to_bytes((MODULUS.bit_length()+7)//8, "little")
        assert sha256(packed).hexdigest() == digest
        print("Cubings, bit length, SHA-256", k, projected.bit_length(), digest)
    print("CPU seconds for the full-size projections", process_time()-start)


if __name__ == "__main__":
    main()
