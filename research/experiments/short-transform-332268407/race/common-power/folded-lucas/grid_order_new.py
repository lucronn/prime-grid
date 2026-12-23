"""Eisenstein descent at Phi_(12*3^a), local controls and a shared trial sieve."""
from ctypes import CDLL, c_uint, c_uint64, c_void_p
from hashlib import sha256
from math import ceil, exp, gcd, log, log1p, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz


M = 3**13
SIDE = 4096
BITS = 37


def arms(start, count):
    for residue in (11, 47):
        values = []
        p = start+(residue-start) % 90
        while len(values) < count:
            if fmpz(p).is_prime():
                values.append(p)
            p += 90
        yield values


def ladder(n, c, x, k):
    """Abscissa of [k]P for y^2 = x^3 + c, difference P of nonzero x."""
    def double(point):
        u, v = point
        a, b = u**3 % n, c*v**3 % n
        return u*(a-8*b) % n, 4*v*(a+b) % n

    a, b = (1, 0), (x, 1)
    for bit in bin(k)[2:]:
        u, v = a
        r, s = b
        numerator = (u*r)**2-4*c*v*s*(u*s+r*v)
        denominator = x*(u*s-r*v)**2
        middle = numerator % n, denominator % n
        a, b = (double(a), middle) if bit == "0" else (middle, double(b))
    return a


def affine(n, x, c, k):
    """Independent twisted affine computation. Use d=x^3+c and Y^2=X^3+d^3 c."""
    d = (x**3+c) % n
    origin = (d*x % n, d*d % n)
    def add(a, b):
        if a is None or b is None:
            return a or b
        u, v = a
        r, s = b
        if u == r:
            if (v+s) % n == 0:
                return None
            slope = 3*u*u*pow(2*v, -1, n) % n
        else:
            slope = (v-s)*pow(u-r, -1, n) % n
        z = (slope*slope-u-r) % n
        return z, (slope*(u-z)-v) % n
    result = None
    for bit in bin(k)[2:]:
        result = add(result, result)
        if bit == "1":
            result = add(result, origin)
    return None if result is None else result[0]*pow(d, -1, n) % n


def witness(n, c, x, m, p, q):
    s = (m+1)//2
    base = p*q
    u, v = ladder(n, c, x, base**(2*m-s))
    if gcd(u*v, n) != 1:
        return None
    return u*pow(v, -1, n) % n


def direct_check(n, c, x, order, p, q):
    if x is None or gcd(x*(x**3+c), n) != 1:
        return False
    u, v = ladder(n, c, x, order)
    if v or gcd(u, n) != 1:
        return False
    return all(gcd(ladder(n, c, x, order//factor)[1], n) == 1 for factor in (p, q))


def check(n, c, x, order, p, q):
    """Share the long multiplier between all three order conditions."""
    if x is None or gcd(x*(x**3+c), n) != 1:
        return False
    prefix, remainder = divmod(order, p*q)
    if remainder or prefix < 1:
        raise ValueError("Order must be a positive multiple of both primes")
    u, v = ladder(n, c, x, prefix)
    if gcd(u*v, n) != 1:
        return False
    intermediate = u*pow(v, -1, n) % n
    return direct_check(n, c, intermediate, p*q, p, q)


def controls():
    tested = accepted = deleted = 0
    for m, size in ((3, 28), (9, 10)):
        left, right = arms(11, size)
        s = (m+1)//2
        for p in left:
            for q in right:
                r = p*q
                assert min(p,q) > s
                w, order, c = r**(2*m), r**s, 125*r
                n = w*w-w+1
                prime = bool(fmpz(n).is_prime())
                tested += 1
                assert pow(r, (n-1)//3, n) == pow(w, 4, n)
                assert fmpz(c).jacobi(n) == -1
                x = next(i for i in range(1, 500) if fmpz(i**3+c).jacobi(n) == 1)
                y = witness(n, c, x, m, p, q)
                passed = check(n, c, y, order, p, q)
                assert passed == direct_check(n, c, y, order, p, q)
                if prime:
                    assert affine(n, x, c, r**(2*m-s)) == y
                    assert affine(n, x, c, w) is None
                    for factor in (p,q):
                        missing = affine(n, y, c, factor)
                        assert not check(n, c, missing, order, p, q)
                        assert not direct_check(n, c, missing, order, p, q)
                        deleted += 1
                assert passed == prime
                accepted += passed
    print("Reduced inputs, certified primes, deleted prime-order controls", tested, accepted, deleted)


def trial_list(bits=BITS):
    step = 12*M
    for q in range(step+1, 1 << bits, step):
        if fmpz(q).is_prime():
            z = ((1+int(fmpz(q-3).sqrtmod(q)))*((q+1)//2)) % q
            assert (z*z-z+1) % q == 0
            yield q, z


def screen_with_counts(bits, prior_bits):
    """Count all strikes against the population surviving the prior cutoff."""
    if not 0 <= prior_bits <= bits:
        raise ValueError("The prior cutoff must be between zero and the final cutoff")
    left, right = arms(70_000_000, SIDE)
    primes, roots = map(list, zip(*trial_list(bits)))
    assert set(primes).isdisjoint(left+right)
    arrays = [np.array(values, dtype=np.uint64) for values in (left, right, primes, roots)]
    first = np.zeros((SIDE, SIDE), dtype=np.uint16)
    prior = int(np.searchsorted(arrays[2], 1 << prior_bits))
    counts = np.zeros(len(primes), dtype=np.uint32)
    with TemporaryDirectory() as temp:
        lib = Path(temp)/"new.so"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-shared", "-fPIC",
             "-O3", "-Wall", "-Wextra", "-Werror", str(Path(__file__).with_suffix(".cpp")),
             "-o", str(lib)], check=True)
        sieve = CDLL(str(lib)).check_grid
        sieve.argtypes = [c_void_p, c_void_p, c_uint, c_void_p, c_void_p, c_uint,
                          c_uint64, c_void_p, c_uint, c_void_p]
        a, b, q, z = [x.ctypes.data for x in arrays]
        assert sieve(a, b, SIDE, q, z, len(primes), M, first.ctypes.data,
                     prior, counts.ctypes.data) == 0
    print("Input and trial endpoints", left[0], left[-1], right[0], right[-1], len(primes),
          primes[0], primes[-1])
    for i,j in ((0,0),(0,1),(4,10),(74,210),(2310,125),(SIDE-1,SIDE-1)):
        r = left[i]*right[j]
        hit = next((k for k,q in enumerate(primes,1)
                    if (pow(r,4*M,q)-pow(r,2*M,q)+1) % q == 0), 0)
        assert first[i,j] == hit
    return left, right, primes, first, counts


def screen(bits=BITS):
    """Return the first striking trial index per label, with zero for survivors."""
    left, right, primes, first, _ = screen_with_counts(bits, bits)
    return left, right, primes, first


def production():
    left, right, primes, first = screen()
    live = first == 0
    count = int(live.sum())
    for bits in (26, 30, 34, BITS):
        n = int(np.searchsorted(primes, 1 << bits))
        model = SIDE**2*prod(1-4*M/(q-1) for q in primes[:n])
        print("Bits, eligible primes, retained, uniform model", bits, n, count+int((first>n).sum()), model)
    print("Mask", sha256(live).hexdigest())
    for r in (left[0]*right[0], left[-1]*right[-1]):
        power = arb(r).log()*4*M
        lengths = []
        for unit in (2, 10):
            length = int((power/arb(unit).log()).floor().unique_fmpz())+1
            assert (length-1)*arb(unit).log() < power-arb(2)**(-128)
            lengths.append(length)
        bits, digits = lengths
        assert digits >= 100_000_000
        phi = exp(np.euler_gamma)*BITS/bits
        median = ceil(-log(2)/log1p(-phi))
        s = (M+1)//2
        print("Bits, digits, order bits, producer bits, median, modeled total chance",
              bits, digits, s*log(r,2), (2*M-s)*log(r,2), median, 1-exp(count*log1p(-phi)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    controls()
    print("Controls CPU seconds", process_time()-start)
    production()
    print("Total CPU seconds without compiler", process_time()-start)
