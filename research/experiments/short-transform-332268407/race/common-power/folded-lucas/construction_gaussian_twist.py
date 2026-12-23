"""Degree-32 Gaussian norm family and a deterministic elliptic primality check."""

from itertools import product
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_ctx, fmpz_poly


R = 166_096_160
A_VALUES = range(42_010, 524_288, 30)
B_VALUES = range(1, 40_000, 10)
PHI64 = fmpz_poly.cyclotomic(64)


def gaussian(a, b):
    """Return u,v with u+iv = -i (a+bi)^16."""
    x, y = a, b
    for _ in range(4):
        x, y = x*x-y*y, 2*x*y
    return y, -x


def size_checks():
    # The two extreme choices bound all sizes without constructing a large N.
    assert R % 16 == 0
    assert A_VALUES[0] % 30 == 10 and A_VALUES.step == 30
    assert B_VALUES[0] % 10 == 1 and B_VALUES.step == 10
    assert len(A_VALUES)*len(B_VALUES) == 64_304_000
    low = A_VALUES[0]**2 + B_VALUES[0]**2
    high = A_VALUES[-1]**2 + B_VALUES[-1]**2
    assert high < 2**39 and high**8 < 2**312
    assert R > 314
    ctx.prec = 144
    t = arb(2)**R
    lower = 2*(t*low**8-1).log()/arb(10).log()
    upper = 2*(t*high**8+1).log()/arb(10).log()
    assert 100_000_000 < lower < upper < 100_000_036
    print("Labels, lower and upper decimal logs",
          len(A_VALUES)*len(B_VALUES), float(lower), float(upper))
    print("X-coordinate doublings and modular products", R-1, 4*(R-1))

    # Evaluate a target-size example in the small coefficient representation.
    a, b = A_VALUES[0], B_VALUES[0]
    u, v = gaussian(a, b)
    assert u*u + v*v == low**16
    assert v and max(abs(u), abs(v)) < 2**312
    for modulus in (3, 5, 8, 64, 193, 1009, 65537):
        z = pow(2, R//16, modulus)
        norm = direct_norm(a, b, z)
        value = 1 + pow(2, R+1, modulus)*u + pow(2, 2*R, modulus)*low**16
        assert (norm-value) % modulus == 0
    print("First label a,b and coefficients u,v", a, b, u, v)


def direct_norm(a, b, z, constant=1):
    # Evaluate without using Gaussian arithmetic, since i = ζ^16.
    f = fmpz_poly([constant, -a*z]+[0]*15+[-b*z])
    return int(PHI64.resultant(f))


class Nonunit(Exception):
    pass


def invert(x):
    if not x.is_unit():
        raise Nonunit
    return x.inverse()


def add(p, q):
    """Affine law on 120y² = x³ - x. Reject ambiguous branches."""
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    z, w = q
    if x == z:
        if y+w == 0:
            return None
        if y != w:
            raise Nonunit
        slope = (3*x*x-1)*invert(240*y)
    else:
        slope = (w-y)*invert(z-x)
    t = 120*slope*slope-x-z
    return t, slope*(x-t)-y


def multiply(p, k):
    if k < 0:
        p = (p[0], -p[1])
    out = None
    for bit in bin(abs(k))[2:]:
        out = add(out, out)
        if bit == "1":
            out = add(out, p)
    return out


def elliptic_check(a, b, r):
    """Return a primality decision for the stated family; scaled replay only."""
    d = a*a+b*b
    if not (a > 0 and b > 0 and r >= 16 and r % 16 == 0 and
            gcd(d, 30) == 1 and d**8 <= (1 << r)-3):
        raise ValueError("Outside the Gaussian norm family")
    u, v = gaussian(a, b)
    n = 1 + (u << (r+1)) + (d**16 << (2*r))
    ring = fmpz_mod_ctx(n)
    try:
        i = -ring(1+(u << r))*invert(ring(v << r))
        assert i*i == -1
        p = (ring(5), ring(1))
        ip = (ring(-5), i)
        q = add(multiply(p, u), multiply(ip, v))
    except Nonunit:
        return False
    if q is None:
        return False
    x, z = q[0], ring(1)
    for _ in range(r-1):
        left, right = (x+z)*(x-z), 2*x*z
        plus, minus = (left+right)**2, (left-right)**2
        x, z = plus+minus, plus-minus
    return x == z and z.is_unit()


def rational_endpoint(a, b, r, n):
    """Put the common doublings first and use a short rational suffix."""
    _, v = gaussian(a, b)
    if gcd(v, n) != 1:
        return False

    def double(p):
        x, z = p
        return (x*x+z*z)**2 % n, 4*x*z*(x*x-z*z) % n

    def differential(p, q, difference):
        x, z = p
        y, w = q
        dx, dz = difference
        return dz*(x*y+z*w)**2 % n, dx*(x*w-z*y)**2 % n

    base = (5, 1)
    for _ in range(r-1):
        base = double(base)
    if gcd(base[0]*base[1], n) != 1:
        return False

    left, right = base, double(base)
    for bit in bin((a*a+b*b)**16)[3:]:
        middle = differential(left, right, base)
        if bit == "0":
            left, right = double(left), middle
        else:
            left, right = middle, double(right)
    x, z = left
    return (x+z) % n == 0 and gcd(z, n) == 1


def independent_prime_check(a, b, r, n):
    """Use Python integers and the fully affine doubling law at a prime."""
    u, v = gaussian(a, b)
    i = (-(1+(u << r))*pow(v << r, -1, n)) % n
    root = pow((a+b*i) << (r//16), -1, n)
    assert pow(root, 16, n) == i and pow(root, 32, n) == n-1
    assert (1-((a*root+b*pow(root, 17, n)) << (r//16))) % n == 0
    assert pow(5, (n-1)//2, n) == n-1 and pow(120, (n-1)//2, n) == 1
    # Apply the rational scalar [d^16 T/2], independently of the Gaussian law.
    scalar = (a*a+b*b)**16 << (r-1)
    x, y = 5, 1
    for bit in bin(scalar)[3:]:
        slope = (3*x*x-1)*pow(240*y, -1, n) % n
        new_x = (120*slope*slope-2*x) % n
        y = (slope*(x-new_x)-y) % n
        x = new_x
        if bit == "1":
            slope = (y-1)*pow(x-5, -1, n) % n
            new_x = (120*slope*slope-x-5) % n
            y = (slope*(x-new_x)-y) % n
            x = new_x
    # d^16 = λ·conjugate(λ), and conjugate(λ) exchanges (1,0) and (-1,0).
    assert u % 2 == 0 and v % 2 == 1
    assert (x, y) == (n-1, 0)


def controls():
    rows = []
    for r, a, b in product(range(32, 145, 16), range(1, 24), range(1, 24)):
        d = a*a+b*b
        if gcd(d, 30) != 1 or d**8 > (1 << r)-3:
            continue
        u, v = gaussian(a, b)
        n = (1+(u << r))**2 + (v << r)**2
        z = 1 << (r//16)
        assert n == direct_norm(a, b, z)
        assert direct_norm(a, b, z, 3) == 3**32 + (u << (r+1))*3**16 + (d**16 << (2*r))
        assert n % 8 == 1 and n % 15 == 2
        assert n < ((1 << r)-1)**4
        assert (gcd(n, 32*(1+(u << r))) == 1) == (gcd(n, v) == 1)
        rows.append((a, b, r, n))

    assert len(rows) == len({n for _, _, _, n in rows}) == 828
    start = process_time()
    answers = [elliptic_check(a, b, r) for a, b, r, _ in rows]
    elliptic = process_time()-start
    start = process_time()
    rational = [rational_endpoint(*row) for row in rows]
    suffix = process_time()-start
    start = process_time()
    exact = [bool(fmpz(n).is_prime()) for _, _, _, n in rows]
    direct = process_time()-start
    assert answers == rational == exact and sum(exact) == 23
    primes = [row for row, ok in zip(rows, exact) if ok]
    for row in primes:
        independent_prime_check(*row)
    print("Distinct labels, primes, composites", len(rows), len(primes), len(rows)-len(primes))
    print("First prime a,b,r,N", *primes[0])
    print("Gaussian, rational and FLINT CPU seconds",
          round(elliptic, 5), round(suffix, 5), round(direct, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    start = process_time()
    size_checks()
    controls()
    print("Total CPU seconds", round(process_time()-start, 5))
