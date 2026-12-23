"""Small-denominator cubic Jacobi computation and an independent local reference."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt, prod
from time import perf_counter

from dyadic import N_BITS
from eta import BOUND
from overlap_check import factor
from structure import primes_through


def norm(x):
    a, b = x
    return a*a-a*b+b*b


def product_eis(x, y):
    """Coordinates in 1, omega with omega^2+omega+1 = 0."""
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d


def remainder(x, y):
    c, d = y
    size = norm(y)
    a, b = product_eis(x, (c-d, -d))
    multiple = product_eis(y, ((a+size//2)//size, (b+size//2)//size))
    result = (x[0]-multiple[0], x[1]-multiple[1])
    assert norm(result) < size
    return result


def primary(x):
    """Return j and a signed omega^j multiple equal to -1 modulo 3."""
    a, b = x
    for j in range(3):
        if b % 3 == 0:
            assert a % 3
            return j, (a, b) if a % 3 == 2 else (-a, -b)
        a, b = -b, a-b
    raise ValueError("argument divisible by 1-omega")


def jacobi(x, denominator):
    """Exponent in {0,1,2}. A common factor gives None."""
    assert denominator > 0 and denominator % 3
    y = primary((denominator, 0))[1]
    label = 0
    while norm(y) > 1:
        a, b = remainder(x, y)
        if a == b == 0:
            return None
        while (a+b) % 3 == 0:
            # The supplementary law for (1-omega) at a primary denominator.
            label += 2*((y[0]+1)//3)
            a, b = (2*a-b)//3, (a+b)//3
        j, x = primary((a, b))
        label -= j*((norm(y)-1)//3)
        x, y = y, x
    return label % 3


def compressed(n, k, t):
    """Evaluate the symbol using only small moduli, without constructing N."""
    assert n >= 3 and n % 2 and k % 3 == 1
    d = 2*k
    c = 1+3*d*t*t
    common = gcd(c, d*pow(2, n-1, c)-1)
    if common != 1:
        return None, common
    x = pow(2, (n-1)//2, 3*c)
    j, rotated = primary((x+t, 2*t))
    label = jacobi(rotated, c)
    assert label is not None
    residue = (k*pow(2, n, 9)-1) % 9
    return (label-j*((residue**2-1)//3)) % 3, common


@cache
def split_root(p):
    return next(w for x in range(2, p) if (w := pow(x, (p-1)//3, p)) != 1)


def local(x, p):
    """Use two linear evaluations or direct F_(p^2) powering at an inert prime."""
    if norm(x) % p == 0:
        return None
    if p % 3 == 1:
        w = split_root(p)
        a, b = x
        ratio = (a+b*w)*pow(a+b*w*w, -1, p) % p
        return (1, w, w*w % p).index(pow(ratio, (p-1)//3, p))
    out = (1, 0)
    for bit in bin((p*p-1)//3)[2:]:
        out = product_eis(out, out)
        if bit == "1":
            out = product_eis(out, x)
        out = out[0] % p, out[1] % p
    return ((1, 0), (0, 1), (p-1, p-1)).index(out)


def global_code(x, factors):
    total = 0
    for p, e in factors:
        code = local(x, p)
        if code is None:
            return None
        total += e*code
    return total % 3


def euclidean_checks():
    counts = Counter()
    primes = primes_through(12)
    for d in range(5, 128, 2):
        if d % 3 == 0:
            continue
        factors = factor(d, primes)
        for x in product(range(-8, 9), repeat=2):
            code = jacobi(x, d)
            assert code == global_code(x, factors), (x, d, code, factors)
            counts[code] += 1
    print("Euclidean vs local", dict(counts))


def tagged():
    primes = primes_through(isqrt(BOUND+10000))
    tags = []
    for p in range(BOUND+3, BOUND+10000, 6):
        if p % 3 != 1 or any(p % q == 0 for q in primes):
            continue
        tags.append(p)
        if len(tags) == 21:
            break
    assert len(tags) == 21
    parameters = []
    for p in tags:
        s = (1+2*split_root(p)) % p
        x = pow(2, (N_BITS-1)//2, p*p)
        t = x*pow(s, -1, p) % p
        if (x*x+3*t*t) % (p*p) == 0:
            t += p
        parameters.append(t)
    for i, p in enumerate(tags):
        for j, t in enumerate(parameters):
            residue = (pow(2, N_BITS-1, p*p)+3*t*t) % (p*p)
            assert residue and (residue % p == 0) == (i == j)
    print("private tags", min(tags), max(tags), "largest t bits", max(parameters).bit_length())


def independent_parameters():
    m = prod(p for p in primes_through(61) if p > 3)
    values = [i*m for i in range(1, 32) if i % 3]
    assert len(values) == 21
    for i in range(1, 32):
        for j in range(1, i):
            if i % 3 and j % 3:
                delta = i*i-j*j
                while delta > 1:
                    common = gcd(6*m, delta)
                    assert common > 1
                    delta //= common
    for k in (1, 4, 7, BOUND):
        moduli = [1+6*k*t*t for t in values]
        assert all(c % 9 == 7 for c in moduli)
        assert all(gcd(a, b) == 1 for a, b in product(moduli, repeat=2) if a != b)
    print("independence multiplier", m, "max t and C bits",
          max(values).bit_length(), max(moduli).bit_length())


def targets():
    for t in (0, 1, 2, 2**192-1):
        start = perf_counter()
        values = [compressed(N_BITS, k, t) for k in (1, 4, 7, BOUND)]
        elapsed = perf_counter()-start
        bits = (1+6*BOUND*t*t).bit_length()
        if t == 1:
            assert bits == 31
        print("raw arithmetic C bits, label/gcd, ms for four", bits, values, 1000*elapsed)


if __name__ == "__main__":
    euclidean_checks()
    independent_parameters()
    tagged()
    targets()
