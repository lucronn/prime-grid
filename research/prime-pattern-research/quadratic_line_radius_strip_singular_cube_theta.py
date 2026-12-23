"""Small theta lifts, quadratic interpolation and clean singleton probabilities."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt, prod

from flint import fmpz_mat

from primitive import divisors
from quadratic_line_radius_strip_singular_cancel_cube import joint, vertices
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    FALSE, HIGH, LOW, START, down,
)
from theta_decode import Field, powers


def dependent(t):
    return (3**t-2*2**t+1)//2


def production():
    size = 2**23
    all_four = comb(size-1, 3)
    exceptional = dependent(23)
    debit = size*FALSE
    single = (LOW-(size-1)*joint(2)[1]+comb(size-1, 2)*joint(3)[0]
              -(all_four-exceptional)*joint(4)[1]-exceptional*joint(3)[1])
    empty = 1-size*HIGH+comb(size, 2)*joint(2)[0]-comb(size, 3)*joint(3)[1]-debit
    assert single-debit > Fraction(14, 10**9) and empty > Fraction(1, 4)
    print("dependent, clean per fixed vertex, anywhere, none",
          exceptional, down(single-debit), down(size*single-debit), down(empty))
    for target in (Fraction(1, 2), Fraction(".555154046426")):
        print("required supports for nonzero probability", float(target),
              int((target-Fraction(1, 2**100))/(4*(HIGH+FALSE)))+1)
    # Three index choices, two signed spacings, the fourth support and a union bound.
    difference_bits = 166_085_108+START+170-3
    exponent = (3*170-START+2+2*262_144+Fraction(difference_bits, 8)
                +4+(START+170)//2+4*23+27)
    assert exponent < -41_000_000
    print("quadratic exception log2 upper", float(exponent))
    assert 23*9-23*16+1 == -160
    assert 106**23 > 2**154 and 23*53*52//2 < 32768
    assert 4*8*16*32 > 511
    assert 2_063_689-670_000-600_000 > 16*32768


def flat_checks():
    for t in (3, 4):
        cube = vertices(t)
        bad = sum(fmpz_mat(rows).rank() < 3 for rows in combinations(cube[1:], 3))
        assert bad == dependent(t)
        print("dimension, dependent quartets at zero", t, bad)
    for mask in range(256):
        count = (mask >> 1).bit_count()
        bound = (mask & 1)*(1-count+comb(count, 2)-comb(count, 3))
        assert bound <= (mask == 1)
    print("singleton event checks", 256)


def directions(choice):
    return [2**i+136*sum(2**(j*i) for j in range(2, 6) if choice & (1 << (j-2)))
            for i in range(3)]


def dot(r, steps):
    return sum(x*y for x, y in zip(r, steps))


def energy(r):
    return sum(x*(x-1)//2 for x in r)


def initial(D, wheel):
    return 2**30*D*wheel+D*(2*pow(D, -1, wheel) % wheel)-1


def exact_lift(heights):
    stats = Counter()
    field = Field(8)
    tags = powers(field, field.generator(17), 17)
    vectors = [r for r in product(range(-1, 3), repeat=3) if energy(r) <= 1]
    for a, choice, u in product(heights, (0, 1, 2, 4, 8, 15), range(2)):
        D = 2**a
        m = 255*D
        C = initial(D, 255)
        steps = directions(choice)
        top = C+m*(u+sum(steps))
        unit = m//(24*17)
        unprotected = C//(36*unit)
        residue = (top-12*m)*pow(24*unit, -1, 17**2) % 17**2
        B = unit*(unprotected+(residue-unprotected) % 17**2)
        assert 2*(24*B-m*sum(steps)) > top
        binary = lifted = missing = 0
        for r in vectors:
            height = energy(r)
            base = top-m*dot(r, steps)
            label = base-24*B*height
            tag = tags[dot(r, (1, 2, 4)) % 17]
            bit = divisor_mark(label)
            if height:
                assert label % 17 == 0 and label % (17**2) and not bit
                stats["shell terms"] += 1
            elif bit:
                binary ^= tag
            if bit:
                lifted ^= tag
            if divisor_mark(base-24*unit*unprotected*height):
                missing ^= tag
        assert lifted == binary
        stats["rows"] += 1
        stats["unprotected errors"] += missing != binary
    print("heights, exact lift", heights, dict(stats))


def fixed_lift():
    primes = (5, 11, 13, 17)
    D = 2**9
    P = prod(primes)
    m = 3*D*P
    C = initial(D, 3*P)
    unit = m//(24*P)
    residue = 0
    for h, p in enumerate(primes, 1):
        residue += (P//p)*C*pow((P//p)*24*unit*h, -1, p)
    floor = C//(108*unit)
    B = (floor+(residue-floor) % P)*unit
    steps = directions(15)
    stats = Counter()
    for r in product(range(-2, 4), repeat=3):
        h = energy(r)
        if not 1 <= h <= 4:
            continue
        p = primes[h-1]
        base = C+m*(sum(steps)-dot(r, steps))-24*B*h
        assert base > 0 and base % p == 0
        exceptional = -(base//p)*pow(m//p, -1, p) % p
        stats["vectors"] += 1
        for u in range(p):
            label = base+m*u
            assert (label % (p*p) == 0) == (u == exceptional)
            if divisor_mark(label):
                assert u == exceptional
                stats["survivors"] += 1
            stats["terms"] += 1
    print("four shells", dict(stats))


def fits(values):
    """Translate the first parameter to zero and enumerate the other spacings."""
    diffs = [2*(value-values[0]) for value in values[1:]]
    spacings = [[sign*d for d in divisors(abs(diff)) for sign in (-1, 1)]
                for diff in diffs[:2]]
    for first, second in product(*spacings):
        if first == second:
            continue
        a, rem = divmod(diffs[0]//first-diffs[1]//second, first-second)
        b = diffs[0]//first-a*first
        if rem or not a or (a+b) % 2:
            continue
        discriminant = b*b+4*a*diffs[2]
        if discriminant < 0:
            continue
        root = isqrt(discriminant)
        if root*root == discriminant and any((s*root-b) % (2*a) == 0 for s in (-1, 1)):
            return True
    return False


def interpolations():
    assert fits([0, 1, 4, 9])
    cube = vertices(3)
    quartets = [points for points in combinations(cube, 4)
                if fmpz_mat([[1]+v for v in points]).rank() == 4]
    for choice in (0, 1, 2, 8):
        steps = directions(choice)
        matches = sum(fits([dot(v, steps) for v in points]) for points in quartets)
        print("direction mask, independent quartets, quadratic fits", choice, len(quartets), matches)


if __name__ == "__main__":
    production()
    flat_checks()
    exact_lift((13, 15))
    exact_lift((17, 19))
    fixed_lift()
    interpolations()
