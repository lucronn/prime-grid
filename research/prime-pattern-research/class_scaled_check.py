"""Audit the fixed triple, rational Taylor inputs and signature counting."""

from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm, prod

from class_scaled_bounds import LIMIT, signature_bound
from class_slopes import precision
from dyadic import N_BITS
from structure import primes_through


def fixed_triple():
    # Independent of the dynamic generation of kernels and the linear quotient.
    odd = (5, 13, 1033, 1109, 1381, 3761, 6271, 156229, 178613, 232681,
           306193, 969481, 63611389, 95871917, 98002601)
    assert prod(odd[:5]) > LIMIT
    kernels = [prod(sub) for size in range(5) for sub in combinations(odd, size)
               if prod(sub) <= LIMIT]
    assert len(kernels) == 88
    primes = [p for p in primes_through(53) if p >= 5]
    values = []
    for d in kernels:
        if 3*d % 8 != 1 or d % 3 != 1:
            continue
        for v in range(1, isqrt(LIMIT//d)+1):
            k = d*v*v
            if k % 3 != 1:
                continue
            values.append(k)
            for p in primes:
                shift = k*pow(2, (N_BITS-1)//2, p) % p
                n = (k*pow(2, N_BITS, p)-1) % p
                square = prod(n+(2*i*shift+1)**2 for i in (1, 2, 3))
                if pow(square, p//2, p) == p-1:
                    break
            else:
                raise AssertionError(k)
    assert len(set(values)) == 44
    print("triple checked from congruent squares", len(values))


def signature_controls():
    primes = [p for p in primes_through(250) if p > 127][:12]
    products = [1]
    for p in primes:
        products.extend([v*p for v in products])
    for size in (1, 2, 3):
        floor_count = sum(sum((p**8).bit_length()-1 for p in primes if v % p == 0)
                          <= 224*size for v in products)
        assert signature_bound(primes, size) == floor_count
        assert sum(v <= LIMIT**size for v in products) <= floor_count
    print("subset budgets", 3*len(products))


def polynomial_product(f, g):
    out = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i+j] += a*b
    return out


def taylor_audit(f, common):
    """Independent integer recurrence, with a normalised mixed-degree product."""
    size = len(f)-1
    d = size//2
    scale = 4**d * common**(size-d)
    root = [scale]
    for j in range(1, d+1):
        cross = sum(root[i]*root[j-i] for i in range(1, j))
        entry = (scale**2*f[j]-cross)/(2*scale)
        assert entry.denominator == 1
        root.append(entry.numerator)
    diff = [scale**2*c for c in f]
    for i, value in enumerate(polynomial_product(root, root)):
        diff[i] -= value
    assert not any(diff[:d+1])
    assert all(c.denominator == 1 for c in diff)
    if not any(diff):
        return False
    exponent = precision(size, common, 40)+1
    t = 1 << exponent
    y2 = scale**2*sum(c*t**j for j, c in enumerate(f))
    approx = sum(a*t**j for j, a in enumerate(root))
    assert max(abs(c) for c in diff) < t
    assert y2.denominator == 1 and isqrt(y2.numerator)**2 != y2
    assert (y2-approx**2) % t**(d+1) == 0
    assert (isqrt(y2.numerator)+1+abs(approx))*2*(scale & -scale) < t**(d+1)
    return True


def translated():
    shifts = [(1, 0), (2, 0), (0, 2), (1, 1), (2, 3), (3, 2), (4, 4)]
    common = lcm(*range(1, 6))
    audits = identities = nonunits = 0
    for k in (1, 4, 7, 19, 25, 127, LIMIT-3):
        polys = []
        for i, b in shifts:
            constant = b*(b+1)
            linear = 2*k*i*(2*b+1)
            quadratic = 2*k*(1+2*k*i*i)
            for t in (4, 16, 128):
                x = 2*k*i*t+b
                n = 8*k*t*t-1
                assert constant+linear*t+quadratic*t*t == 2*k*t*t+x*(x+1)
                g = gcd(n, 2*x+1)
                assert (2*k*i*i-(2*b+1)**2) % g == 0
                nonunits += g != 1
            entries = [constant, linear, quadratic] if b else [linear, quadratic]
            poly = [Fraction(a, entries[0]) for a in entries]
            assert all(common % c.denominator == 0 for c in poly)
            polys.append(poly)
        for size in range(1, len(polys)+1):
            for subset in combinations(polys, size):
                f = [Fraction(1)]
                for poly in subset:
                    f = polynomial_product(f, poly)
                if taylor_audit(f, common):
                    audits += 1
                else:
                    identities += 1
        assert not taylor_audit(polynomial_product(polys[1], polys[1]), common)
    print("mixed Taylor exclusions, square identities, individual nonunits",
          audits, identities, nonunits)


if __name__ == "__main__":
    fixed_triple()
    signature_controls()
    translated()
