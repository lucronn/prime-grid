"""Compress varying-center lattices using five powers of a common binary radix."""

from itertools import combinations
from math import gcd
from random import Random
from time import process_time

from flint import ctx, fmpz_mat, fmpz_poly, nmod_poly

from proth_diffusion_fareypool import FIRST, SIZE, U

LIMBS = 5
BATCH = 128
PRIME = 2147483647
AC = 928
Y_BITS = 55_365_467


def patterns():
    rng = Random(2026121801)
    for _ in range(BATCH):
        yield [(rng.randrange(1-2**64, 2**64), rng.randrange(1-2**64, 2**64))
               for _ in range(LIMBS)]


def det3(a, b, c):
    return (a[0]*(b[1]*c[2]-c[1]*b[2]) - b[0]*(a[1]*c[2]-c[1]*a[2])
            + c[0]*(a[1]*b[2]-b[1]*a[2]))


def column_data(d, digits):
    # The first block of three columns is the identity. Form the other five.
    zero = d*0
    center = [zero]+digits
    square = [zero for _ in range(11)]
    for j, a in enumerate(center):
        for k, b in enumerate(center):
            square[j+k] += a*b
    data = []
    for terms, shift in [(center, 0), (center, 1), (center, 2), (square, 0), (square, 1)]:
        coeff = [zero]*shift+terms+[zero]*(12-shift-len(terms))
        sign = -1 if terms is center else 1
        data.append([sign*(d*coeff[k]-coeff[k+6]) for k in range(6)])
    return data


def projection(d, digits):
    """Expand the three five-row determinants along the final two rows."""
    data = column_data(d, digits)
    cross = []
    for i, j in combinations(range(5), 2):
        others = [row[3:] for k, row in enumerate(data) if k not in (i, j)]
        minor = det3(*others)
        cross.append((i, j, (-1)**(i+j+1)*minor))

    def wedge(r, s):
        return sum(coef*(r[i]*s[j]-r[j]*s[i]) for i, j, coef in cross)

    for t in (0, 1):
        low = [-(row[0]+row[1]*t+row[2]*t*t) for row in data]
        linear = [d, d*t, d*t*t, 0, 0]
        quadratic = [0, 0, 0, d, d*t]
        yield wedge(low, quadratic)**2-wedge(low, linear)*wedge(linear, quadratic)


def common(d, digits):
    f, g = projection(d, digits)
    return f.gcd(g)


def fixed(pattern, prime):
    s = nmod_poly([0, 1], prime)
    return common(AC*s*s, [a+b*s for a, b in pattern])


def free(pattern, p, sj, limb):
    """Use the variable as a free coefficient, with the label fixed modulo p."""
    h = nmod_poly([0, 1], p)
    digits = [nmod_poly([(b+c*sj) % p], p) for b, c in pattern]
    digits[limb] = h
    d = nmod_poly([(AC*sj*sj)%p], p)
    return common(d, digits)


PRIMES = (5, 7, 11, 13, 17, 19, 23, 31, 37, 41, 43, 47, 53)
LAST = FIRST+6*(SIZE-1)


def free_coverage(pattern, limb):
    modulus, possible = 6, [1]
    trace = []
    for p in PRIMES:
        allowed = []
        for sj in range(p):
            poly = free(pattern, p, sj, limb)
            if poly.is_zero() or poly.roots():
                allowed.append(sj)
        # CRT representatives in [0, modulus*p). Keep every possible label.
        new_modulus = modulus*p
        inv = pow(modulus, -1, p)
        new = []
        for s in possible:
            for a in allowed:
                t = s+(inv*(a-s) % p)*modulus
                first = t+max(0, (FIRST-t+new_modulus-1)//new_modulus)*new_modulus
                if first <= LAST:
                    new.append(t)
        possible = new
        modulus = new_modulus
        trace.append((p, len(allowed), len(possible)))
        if not possible:
            break
    return possible, trace


def height_checks():
    assert 2*U+1 == 6*Y_BITS+5 and 29*2**5 == AC
    assert LAST+1 < 2**29 and AC*LAST**2+1 < 2**68
    for bits, cost in [(93, 864), (1_000_000, 6_000_300)]:
        v = 2*bits+71
        assert 3*v+80 <= cost
        assert 10*v+23 < Y_BITS
        assert 4*v+12 < Y_BITS
        print("coefficient bits, radius bits", bits, Y_BITS-cost)


def full_check():
    start = process_time()
    s = nmod_poly([0, 1], PRIME)
    for pattern in patterns():
        assert fixed(pattern, PRIME) == s**12
    print("fixed templates, label windows, CPU", BATCH, SIZE*BATCH, process_time()-start)
    start = process_time()
    pattern = next(patterns())
    for limb in range(5):
        left, trace = free_coverage(pattern, limb)
        assert not left
        print("free degree, last prime, maximum classes, remaining", limb+1,
              trace[-1][0], max(r[2] for r in trace), len(left))
    print("free coefficient CPU", process_time()-start)


def direct_det(d, digits, value):
    """Independent 8 by 8 integer determinants without the projected formulas."""
    t = fmpz_poly([0, 1])
    center = fmpz_poly([0]+digits)
    modulus = 1+d*t**6
    cols = []
    evals = [[], [], []]
    for j, size in enumerate([3, 3, 2]):
        for i in range(size):
            scale = 1 if j == 0 else d
            f = (scale*t**i*(-center)**j) % modulus
            cols.append([int(f[h]) for h in range(6)])
            for k in range(3):
                evals[k].append(scale*value**i if j == k else 0)
    data = list(map(list, zip(*cols)))
    a, b, c = (fmpz_mat(data+[evals[i], evals[j]]).det()
               for i, j in combinations(range(3), 2))
    return b*b-a*c


def controls():
    rng = Random(2026121802)
    count = 0
    for _ in range(128):
        d = rng.randint(1, 4096)
        digits = [rng.randint(-999, 999) for _ in range(5)]
        for value, r in enumerate(projection(d, digits)):
            assert r == direct_det(d, digits, value)
            count += 1
    # For positive controls replace D by a cube, so 1+D*T^6 factors.
    planted = 0
    for v in range(2, 18):
        for b in range(1, 9):
            d = v**3
            a = rng.randint(1, 19)
            digits = [a, -b*v, -a*v, b*v*v, a*v*v]
            assert list(projection(d, digits)) == [0, 0]
            y = 1 << (31+v)
            n = 1+d*y**6
            center = sum(t*y**i for i, t in enumerate(digits, 1))
            g = gcd(n, center+b)
            assert g < n < g*g
            assert (center+b) == (a*y+b)*(1-v*y*y+v*v*y**4)
            planted += 1
    print("integer determinants, positive controls", count, planted)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    height_checks()
    full_check()
    controls()
    print("internal CPU seconds", round(process_time()-start, 6))
