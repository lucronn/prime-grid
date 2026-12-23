"""Finite differences in weight and valuation checks for the dyadic row."""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, prod

from flint import nmod_poly

from quadratic_line_radius_strip_singular_grid_weight import (
    add, loss, lower_weight, project, raise_weight, required,
)


PRECISION = 40
MOD = 1 << PRECISION
PRIMES = (17, 41, 89, 113, 5)
CUTOFF = 32


def valuation(n):
    if not n:
        return PRECISION
    return (n & -n).bit_length()-1


def cost(e, target, ell):
    change = target-e
    if change > 0:
        return 6 if change == 1 else 4*change
    if change == -1 and ell % 8 == 1:
        return 4
    return sum((target-ell*e) % modulus != 0 for modulus in (24, 12, 6))


def truncate(poly, n):
    return nmod_poly(poly.coeffs()[:n+1], MOD)


def expansions():
    """Write the basis as q^e times an ordinary series in Q=q^3."""
    size = max(PRIMES)*CUTOFF//3
    euler = [0]*(size+1)
    for t in range(-size, size+1):
        exponent = t*(3*t-1)//2
        if exponent <= size:
            euler[exponent] = -1 if t % 2 else 1
    unit = truncate(nmod_poly(euler, MOD)**8, size)
    eisenstein = []
    for power, scale in ((3, 240), (5, -504)):
        series = [1] + [0]*size
        for d in range(1, size+1):
            for i in range(d, size+1, d):
                series[i] += scale*d**power
        eisenstein.append(nmod_poly(series, MOD))
    e4, e6 = eisenstein
    small = truncate(e4, CUTOFF//3)
    power = nmod_poly([1], MOD)
    sources, basis = {}, {}
    for e in range(1, 25):
        power = truncate(power*unit, size)
        if e % 3 == 0:
            continue
        for b in (0, 1):
            series = truncate(power*e6, size) if b else power
            for a in range(25-e):
                key = e, a, b
                full = e <= 16 and a <= 8
                if full:
                    sources[key] = series
                basis[key] = [coefficient(series, e, n) for n in range(CUTOFF+1)]
                if full and a < 8:
                    series = truncate(series*e4, size)
                else:
                    series = truncate(series*small, CUTOFF//3)
    return sources, basis


def coefficient(series, e, n):
    return int(series[(n-e)//3]) if n >= e and (n-e) % 3 == 0 else 0


def hecke(ell, e, a, b, series, basis):
    k = 4*(e+a)+6*b
    factor = pow(ell, k-1, MOD)
    image = [coefficient(series, e, n*ell) for n in range(CUTOFF+1)]
    for n in range(ell, CUTOFF+1, ell):
        image[n] += factor*coefficient(series, e, n//ell)
    vector = {}
    for target in range(ell*e % 3, e+a+1, 3):
        value = image[target] % MOD
        vector[target] = value
        row = basis[target, e+a-target, b]
        for n in range(target, CUTOFF+1, 3):
            image[n] -= value*row[n]
    assert all(x % MOD == 0 for x in image)
    return vector


def finite_checks():
    sources, basis = expansions()
    for ell in PRIMES:
        vectors = {}
        counts = Counter()
        minimum = {}
        for (e, a, b), series in sources.items():
            vector = hecke(ell, e, a, b, series, basis)
            vectors[e, a, b] = vector
            for target, value in vector.items():
                v = valuation(value)
                assert v >= min(PRECISION, cost(e, target, ell))
                counts["entries"] += 1
                counts["visible"] += bool(value)
                delta = target-e
                minimum[delta] = min(v, minimum.get(delta, PRECISION))
                diff = sum((-1)**(a-i)*comb(a, i)*vectors[e, i, b].get(target, 0)
                           for i in range(a+1))
                assert diff % (1 << (4*a)) == 0
        print("Prime, images, entries, visible, minimum costs at -2,-1,+1,+2",
              ell, len(vectors), counts["entries"], counts["visible"],
              *(minimum[i] for i in (-2, -1, 1, 2)))


def initial():
    poly = {(0, 0, 0): 1}
    checked = 0
    for m in range(13):
        current = poly
        for j in range(m+1):
            k = 4+2*m-2*j
            factor = Fraction(4**j * 2**loss(m), factorial(j)*prod(range(k, k+j)))
            coordinates = Counter()
            for (a, b, c), value in project(current, k).items():
                assert a == 0 and 4+4*b+6*c == k
                for p in range(c//2+1):
                    coordinates[p] += factor*value*comb(c//2, p)*(-1728)**p
            for p, value in coordinates.items():
                floor = max(0, 9*p-(m+1)//2-1)
                assert value.denominator % 2 and value.numerator % (1 << floor) == 0
                checked += 1
            current = lower_weight(current)
        # P_m = eta^7 D^m eta, and D=2A.
        next_poly = {key: 2*value for key, value in raise_weight(poly).items()}
        for (a, b, c), value in poly.items():
            add(next_poly, (a+1, b, c), -7*value)
        poly = next_poly
    print("Starting coordinates", checked)


def bound(s):
    d = 2**(s-3)-1
    m = 1+4*d-d.bit_count()+loss(d)
    cap = (d+1)//2+1
    return 1+(3*(m-1)+1+4*cap//3)//15


def paths():
    pairs = 0
    for e in range(1, 257):
        if e % 3:
            for target in range(2*e % 3, 257, 3):
                price = 3*cost(e, target, 17)+4*(e-target)
                assert price >= (14 if e % 3 == 1 else 16)
                pairs += 1
    print("Allowed pairs", pairs)
    for s in range(6, 26):
        print("Depth, previous and additive thresholds", s, required(s), bound(s))
    assert bound(24) < required(15) < bound(25)


if __name__ == "__main__":
    finite_checks()
    initial()
    paths()
