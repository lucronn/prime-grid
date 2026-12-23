"""Odd linear phase and projective-line tests on simultaneous square shells."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import factorial, gcd

from quadratic_cube import shell_points
from quadratic_gaussian import bilinear
from quadratic_single_bounds import M, N, U_BITS, V_BITS
from theta_decode import Field, powers


FIELD = Field(8)
ROOT = FIELD.generator(17)
PHASE = powers(FIELD, ROOT, 17)
REPRESENTATIVES = ((1, 0), (3, 0), (1, 3), (1, 6))


def coordinates(point):
    a, b, c, d = point
    return (a+2*b+4*c+8*d) % 17, (a+9*b+13*c+15*d) % 17


def frequency_orbits():
    assignments = {}
    for index, (r, s) in enumerate(REPRESENTATIVES):
        for k in range(1 if s == 0 else 4):
            first, second = r, (s*4**k) % 17
            for _ in range(8):
                for key in ((first, second), (second, first)):
                    assert key not in assignments
                    assignments[key] = index, k
                first, second = 2*first % 17, 9*second % 17
    for r in range(17):
        for s in range(17):
            expected = (r == 0) != (s == 0) or pow(r*s, 8, 17) == 16
            assert ((r, s) in assignments) == expected
    return assignments


ORBIT = frequency_orbits()


@cache
def weights(a):
    table = Counter()
    for (r, s), key in ORBIT.items():
        table[key] ^= PHASE[(-r-a*s) % 17]
    return table


def synthesize(a, frequencies):
    result = 0
    for (index, k), weight in weights(a % 17).items():
        result ^= FIELD.mul(weight, FIELD.power(frequencies[index], 1 << k))
    return result


def projections(n, counts):
    fibers = defaultdict(Counter)
    for point in shell_points(n):
        z = bilinear(point)
        t, u = coordinates(point)
        assert (t*u-n-11*z) % 17 == 0
        fibers[z][t, u] += 1
    twists = {}
    nonsquare = pow(n, 8, 17) == 16
    for z, distribution in fibers.items():
        total = sum(distribution.values())
        assert total % 16 == 0
        values = [0]*4
        for (t, u), number in distribution.items():
            if number % 2:
                for j, (r, s) in enumerate(REPRESENTATIVES):
                    values[j] ^= PHASE[(r*t+s*u) % 17]
        assert max(values[:2]) <= 1
        assert all(FIELD.power(v, 16) == v for v in values[2:])
        twists[z] = values
        wanted = total//16 % 2
        if nonsquare and z % 17 == 0:
            assert all(distribution[t, n*pow(t, -1, 17) % 17] == total//16 for t in range(1, 17))
            assert values[0] == wanted
            counts["uniform fibers"] += 1
            counts["uniform points"] += total
            counts["nonzero 289 multiples"] += int(z != 0 and z % 289 == 0)
        elif n % 17 and z % 17 == 0:
            counts["square controls"] += 1
            counts["square failures"] += int(values[0] != wanted)
        elif nonsquare:
            counts["off-grid controls"] += 1
            counts["off-grid failures"] += int(values[0] != wanted)
    if not nonsquare:
        return
    for spacing, width in ((136, 1), (136, 2), (136, 3), (136, 5), (136, 8),
                           (136, 17), (2312, 1), (2312, 2)):
        for residue in range(width):
            target = (1+4*residue)*spacing
            modulus = 4*spacing*width
            coarse = modulus//17
            selected = [z for z in fibers if (z-target) % coarse == 0]
            if not selected:
                continue
            cell = [0]*4
            for z in selected:
                for index, value in enumerate(twists[z]):
                    cell[index] ^= value
            recovered = synthesize(n, cell)
            direct = sum(fibers[z][1, n % 17] for z in selected)
            assert recovered == direct % 2
            expected = sum(sum(fibers[z].values()) for z in selected if (z-target) % modulus == 0)
            if coarse % 17:
                assert recovered == expected//16 % 2
                counts["four-twist groups"] += 1
                counts["four-twist ones"] += recovered
            else:
                counts["repeated 17 controls"] += 1
                counts["repeated 17 misses"] += int(recovered != expected//16 % 2)


def projective(n, spacing, width, residue, points, counts):
    """Linearize the shifted bilinear condition over a mixed modulus."""
    modulus = 4*spacing*width
    assert gcd(n, modulus) == 1
    target = (1+4*residue)*spacing
    shift = target*pow(n, -1, modulus) % modulus
    assert shift % 2 == 0 and (shift*shift//2*target) % modulus == 0
    # A projective line is represented by a primitive pair modulo unit scaling.
    # For the toy moduli use the unique pair with each local first unit fixed.
    directions = projective_directions(modulus)
    for a, b, c, d in points:
        first = a-shift//2*(b-d), c-shift//2*(b+d)
        second = -b-d+shift*c, b-d-shift*a
        det = first[0]*second[1]-first[1]*second[0]
        z = bilinear((a, b, c, d))
        assert det == (1+shift*shift//2)*z-shift*n
        hit = (z-target) % modulus == 0
        assert (det % modulus == 0) == hit
        matches = sum((first[0]*v-first[1]*u) % modulus == 0
                      and (second[0]*v-second[1]*u) % modulus == 0 for u, v in directions)
        assert matches == int(hit)
        counts["projective comparisons"] += 1
        counts["hits"] += matches


@cache
def prime_powers(modulus):
    factors = []
    p = 2
    while modulus > 1:
        q = 1
        while modulus % p == 0:
            q *= p
            modulus //= p
        if q > 1:
            factors.append((p, q))
        p += 1
    return factors


def canonical(u, v, modulus):
    return all(u % q == 1 if u % p else v % q == 1 for p, q in prime_powers(modulus))


@cache
def projective_directions(modulus):
    return [(u, v) for u in range(modulus) for v in range(modulus)
            if canonical(u, v, modulus)]


def bounds():
    # A quadratic nonresidue at 17 replaces 16 allowed A-residues by 8.
    assert 17 % 8 == 1 and Fraction(41, 42)**4096 < Fraction(1, 2**136)
    assert Fraction(27**129, factorial(129)) < Fraction(1, 2**100)
    assert Fraction(4, 5)*Fraction(1, 32)*(1-Fraction(1, 2**100)) > Fraction(1, 42)
    assert 1000*(U_BITS+V_BITS-6) > 849*N
    print("Lower exponents for accepted pairs and guaranteed dyadic local directions",
          U_BITS+V_BITS-6, M//2-2)


if __name__ == "__main__":
    bounds()
    stats = Counter()
    for total in [*range(7, 512, 8), *range(575, 2048, 64), 8191]:
        projections(total, stats)
    print("Field root, nonzero frequency positions, twist checks", ROOT, len(ORBIT), dict(stats))
    checks = Counter()
    for total in range(7, 96, 8):
        points = list(shell_points(total))
        for spacing, width in ((8, 1), (8, 2), (16, 2), (24, 1), (24, 3)):
            if gcd(total, spacing*width) == 1:
                for residue in range(width):
                    projective(total, spacing, width, residue, points, checks)
    print("Projective counts", dict(checks))
