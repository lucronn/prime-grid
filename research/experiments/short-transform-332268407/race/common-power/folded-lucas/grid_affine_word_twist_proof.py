"""An exact one-digit base-three test for the powered Gaussian grid."""
from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly
from gmpy2 import powmod


UNITS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def target(a, b, k, m):
    """Return (r, unit) for unit * (2^k (a+bi))^r modulo 1+i(2^k (a+bi))^m."""
    if m < 16 or m & (m-1) or k < m.bit_length()+3:
        raise ValueError("Use m=2^j >= 16, k >= j+4")
    multiplier = (-1)**k
    x = (multiplier*a+1) % 3-1
    y = (multiplier*b+1) % 3-1
    if not x and not y:
        raise ValueError("The base must be nonzero modulo three")
    modulus = 4*m
    exponent = (pow(3, m, modulus*modulus)-1)//modulus
    if x and y:
        shift = 1+2*(x == y)+4*(x < 0)
    else:
        shift = 2*UNITS.index((-x, -y))
    quotient, r = divmod(shift*(m//2)-exponent, m)
    return r, UNITS[quotient % 4]


def gaussian_power(a, b, exponent):
    """Exact Gaussian integer powering for reduced controls."""
    x, y = 1, 0
    for bit in bin(exponent)[2:]:
        x, y = x*x-y*y, 2*x*y
        if bit == "1":
            x, y = x*a-y*b, x*b+y*a
    return x, y


def character_controls():
    """Compute both power-residue symbols directly in each finite-field orientation."""
    variable = nmod_poly([0, 1], 3)
    checked = 0
    for j in range(4, 9):
        m = 1 << j
        k = j+4
        e = (3**m-1)//(4*m)
        assert e % 8 == 5
        for sign in (1, -1):
            polynomial = variable**m-sign*variable**(m//2)-1
            i = pow(variable, m, polynomial)
            assert i*i % polynomial == 2
            inverse = pow(variable, 4*m-1, polynomial)
            for x in (-1, 0, 1):
                for y in (-1, 0, 1):
                    if not x and not y:
                        continue
                    left = (1-(x+y*i)*inverse) % polynomial
                    right = (1-(x-y*i)*variable) % polynomial
                    r, (u, v) = target((-1)**k*x, (-1)**k*y, k, m)
                    residue = (u+v*i)*pow(variable, r, polynomial)
                    assert pow(left, e, polynomial) == (residue*pow(right, e, polynomial)) % polynomial
                    checked += 1
    print("Finite-field transport checks", checked)


def test_one(a, b, k, m):
    """Compare the marked power with FLINT and the integer Euler criterion."""
    assert a*a+b*b < 1 << k
    w = a << k, b << k
    c, d = gaussian_power(*w, m)
    u, v = 1-d, c
    n = u*u+v*v
    assert n % 12 == 5 and (n-1) % (4*m) == 0
    r, (s, t) = target(a, b, k, m)
    assert r % 2 == 1 and 0 < r < m
    x, y = gaussian_power(*w, r)
    x, y = s*x-t*y, s*y+t*x
    value = int(powmod(3, (n-1)//(4*m), n))
    # Divisibility of value - (x+iy) by u+iv via its conjugate, with no primitivity assumption.
    passed = ((value-x)*u-y*v) % n == 0 and ((value-x)*v+y*u) % n == 0
    prime = bool(fmpz(n).is_prime())
    assert prime == passed == (powmod(3, n//2, n) == n-1)
    common = gcd(u, v)
    if common == 1:
        i = -u*pow(v, -1, n) % n
        assert i*i % n == n-1
        assert pow((a+b*i) << k, m, n) == i
        assert passed == (value == (x+i*y) % n)
        if prime:
            assert all(value != (x*p-y*q+i*(y*p+x*q)) % n for p, q in UNITS[1:])
    else:
        assert not prime
        for q, _ in fmpz(common).factor():
            q = int(q)
            if q % 4 == 1:
                assert (q-1) % (4*m) == 0
            else:
                j, rem = divmod(q+1, 2*m)
                assert rem == 0 and (((a*a+b*b) << (2*k))-(-1)**j) % q == 0
    return prime, common


def reduced():
    for m in (16, 32):
        counts = Counter()
        seen = set()
        for k in range(m.bit_length()+3, m.bit_length()+8):
            for a in range(1, 36, 2):
                for b in range(-34, 36, 2):
                    if a*a+b*b >= 1 << k or (a % 3 == b % 3 == 0):
                        continue
                    prime, common = test_one(a, b, k, m)
                    counts["total"] += 1
                    counts["primes"] += prime
                    counts["nonprimitive"] += common > 1
                    if prime:
                        seen.add(((a << k) % 3, (b << k) % 3))
        assert len(seen) == 8
        print("Reduced degree, prime-covered classes, counts", m, len(seen), counts)
    assert test_one(9, 2, 8, 16) == (False, 193)
    assert test_one(9, 16, 9, 16) == (False, 31)


def split_residues(primes):
    """Count both orientations of the odd-real, even-imaginary Gaussian primes."""
    counts = Counter()
    for p in primes:
        previous, a = p, int(fmpz(-1).sqrtmod(p))
        while a*a > p:
            previous, a = a, previous % a
        b = isqrt(p-a*a)
        if not a % 2:
            a, b = b, a
        assert a*a+b*b == p and a % 2 and not b % 2
        counts[a % 3, b % 3] += 1
        counts[a % 3, -b % 3] += 1
    return counts


def production():
    m, k, side = 1 << 21, 54, 1280
    primes = []
    p = 38_570_001
    while len(primes) < 2*side:
        if fmpz(p).is_prime():
            primes.append(p)
        p += 4
    assert primes[-1]**2 < 1 << k
    energy = 4*m*(1 << 28)**2
    assert energy == 1 << 79
    assert (energy+1)**2 < (primes[0]*primes[side] << (2*k))
    left = split_residues(primes[:side])
    right = split_residues(primes[side:])
    print("Prime endpoints", primes[0], primes[side-1], primes[side], primes[-1])
    counts = Counter()
    for (a, b), first in left.items():
        for (c, d), second in right.items():
            position = target(a*c-b*d, a*d+b*c, k, m)
            counts[position] += first*second
    assert sum(counts.values()) == 4*side*side and len(counts) == 8
    assert {r for r, _ in counts} == {738_755, 1_787_331}
    modulus = 4*m
    print("Reduced dyadic exponent", (pow(3, m, modulus**2)-1)//modulus)
    for (r, unit), count in sorted(counts.items()):
        print("Position, unit and raw count", r, unit, count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the checks")
    ctx.threads = 1
    started = process_time()
    production()
    character_controls()
    reduced()
    print("CPU seconds", round(process_time()-started, 3))
