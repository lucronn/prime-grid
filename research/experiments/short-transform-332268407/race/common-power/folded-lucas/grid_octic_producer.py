"""Check the bounds in grid_octic_producer.md on the octic Prime Grid controls."""
from collections import Counter
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from grid_octic import FIRST, LAST, R, value
from grid_octic_point import H, endpoint, parameters, scale, seed, witness
from grid_strip_holdout import small_primes

VARIABLE = fmpz_poly([0, 1])
CUTOFF = 1_000_000


def full_bounds():
    """Integer inequalities for every grid label, without creating the large moduli."""
    assert 1 << 27 <= FIRST < LAST < 1 << 29
    assert R % 3 == 0 and H == 4*R//3+40
    a = 2*R+2
    assert a-H == 27_682_678 and 0 < a-H < R
    lower = 8*(R+27)
    upper = 8*(R+29)+5
    assert (lower, upper) == (332_192_808, 332_192_829)
    assert 4*(a-1) == 332_192_596
    assert upper-2-4*(a-1) == 231
    assert 2*lower-4*H+1 == 442_923_729
    assert 2*lower-3 == 664_385_613
    assert lower-2*H+1 == 221_461_865
    assert lower+2*H-3 == 442_923_749

    polynomial = value(VARIABLE)
    assert polynomial.factor()[1] == [(polynomial, 1)]
    roots = [x for x in range(103) if value(x) % 103 == 0]
    assert roots == [30, 50, 52, 58, 67, 79, 97, 99]
    assert all(polynomial.derivative()(x) % 103 for x in roots)
    assert all(pow(c, 51, 103) == 102 for c in (3, -1))
    assert sum(abs(polynomial[i])*4**i for i in range(8)) < 28*4**8
    assert 28**2*4**16 < 1 << 42
    assert (lower-32-42*7)//16+1 == 20_762_031
    assert 28*LAST**8 < 1 << 237
    assert 474*700_000+96+48*1024 < lower
    print("Local roots mod 103", roots)


def projective_fiber():
    """Exhibit a full affine fiber of the degree-four doubling map."""
    p = 97
    counts = Counter()
    for u in range(p):
        for v in range(p):
            x = (u*u-3*v*v)**2 % p
            z = 4*u*v*(u*u-3*u*v+3*v*v) % p
            assert (x == z == 0) == (u == v == 0)
            counts[x, z] += 1
    assert max(counts.values()) == 16
    print("Largest affine doubling fiber mod 97", max(counts.values()))


def digits(number, base):
    coefficients = []
    while number:
        number, digit = divmod(number, base)
        coefficients.append(digit)
    return fmpz_poly(coefficients)


def check_resultants(r, v, n, shifted, h):
    """Use concrete modular roots from the two passing chains, expressed in both bases."""
    u, z = endpoint(n, shifted, h-2)
    roots = [(u*pow(z, -1, n) % n, 3), (pow(7, (n-1)//4, n), -1)]
    for root, radicand in roots:
        assert (root*root-radicand) % n == 0
        for base, t in ((v << r, VARIABLE), (1 << (r//3), v*VARIABLE**3)):
            numerator = digits(root, base)
            assert numerator(base) == root and t(base) == v << r
            resultant = abs(int(value(t).resultant(numerator**2-radicand)))
            assert resultant and resultant % n == 0
            d = numerator.degree()
            b = max(int(c).bit_length() for c in numerator.coeffs())
            bound = 32+42*d+16*b if t == VARIABLE else 96+474*d+48*b
            assert resultant.bit_length() <= bound


def odd_order_bound(point, n, exponent, primes):
    """Certify a divisor of the point order and a lower bound for its remainder."""
    assert scale(point, exponent, n) is None
    remaining = exponent
    known = 1
    for prime in primes:
        if remaining % prime:
            continue
        power = 1
        while remaining % prime == 0:
            remaining //= prime
            power *= prime
        component = scale(point, exponent//power, n)
        order = 1
        while component is not None:
            component = scale(component, prime, n)
            order *= prime
            assert order <= power
        known *= order
    assert remaining > CUTOFF
    assert scale(point, exponent//remaining, n) is not None
    assert scale(point, known*remaining, n) is None
    return known


def controls():
    primes = tuple(small_primes(CUTOFF))
    assert len(primes) == 78_498
    labels = 0
    passes = 0
    print("r v h seed known-odd-divisor projective-products Euler-squares")
    for r in range(42, 115, 6):
        for v in range(11, 1512, 14):
            h = (4*(r+v.bit_length())+6)//3
            if 2*h > 3*r:
                continue
            n, real, imag = parameters(r, v, h)
            labels += 1
            prime = bool(fmpz(n).is_prime())
            assert prime == (pow(7, (n-1)//2, n) == n-1)
            if not prime:
                continue
            passes += 1
            sign, x, shifted = witness(r, v, h, n, real, imag)
            assert x == seed(n, sign)
            check_resultants(r, v, n, shifted, h)
            d = x**3+1
            point = (d*x % n, d*d % n)
            a = 2*r+2
            size = n+1-2*real
            assert size > (v << r)**8
            exponent, remainder = divmod(size, v*v << (2*a))
            assert not remainder and exponent % 2
            odd_point = scale(point, 1 << a, n)
            assert scale(odd_point, v*v, n) is not None
            assert scale(point, exponent << (a-1), n)[1] == 0
            known = odd_order_bound(odd_point, n, exponent, primes)
            minimum_degree = (known*(CUTOFF+1)) << (2*(a-1))
            products = (minimum_degree**2-1).bit_length()
            squares = ((n-1)//2).bit_length()-1
            assert products > squares
            print(r, v, h, x, known, products, squares)
    assert (labels, passes) == (595, 7)
    print("Labels, primes, resultants", labels, passes, 4*passes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    full_bounds()
    projective_fiber()
    controls()
    print("CPU seconds", round(process_time()-start, 3))
