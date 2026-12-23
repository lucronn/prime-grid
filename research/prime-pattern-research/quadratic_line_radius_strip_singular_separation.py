"""Signed theta classes and separation of the actual binary sections."""

from fractions import Fraction
from functools import cache
from itertools import combinations
from math import isqrt

from primitive import multiply
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_projection_bound import rank


DEPTH = 209_590_315
CUT = 69_863_438
BITS = 55_365_450
LIMIT = 2**17
CROSS = 1024


def heights():
    low2, high2 = log_bounds(Fraction(2))
    low3, high3 = log_bounds(Fraction(3))
    left = (CUT-1)*low3/high2
    right = (DEPTH-CUT-1)*low3/high2
    assert left > 2*BITS+5 and right > 4*BITS
    assert DEPTH*low3/high2 > 332_192_789
    assert DEPTH*high3/low2 < 332_192_791
    # A/B > (2^19-1)^2 + 3^13/2. The pole divisor has degree B/3.
    floor_twice = 2*(2**19-1)**2 + 3**13
    assert 3*floor_twice > 2**40
    assert 3*((2**19-1)**2+3**13) < 2**40
    print("Cut exponent floors, k, rank exponent", int(left), int(right), BITS, BITS-3)


def theta(step, limit):
    return sum(1 << (step*i*i) for i in range(1, isqrt((limit-1)//step)+1, 2))


@cache
def signed(r, m):
    radius = isqrt(8*(CROSS-1)+1)
    return sum(1 << ((u*u-1)//8) for u in range(-radius, radius+1)
               if (u-r) % m == 0)


def cross_checks():
    mask = (1 << CROSS)-1
    for m in (16, 32, 64, 128):
        tested = 0
        for r, s in combinations(range(1, m, 4), 2):
            if (s-r) % (m//2) == 0:
                continue
            lhs = multiply(signed(r, m), signed(s, m))
            lhs ^= multiply(signed(r+m//2, m), signed(s+m//2, m))
            parent = signed((r+s)//2, m//2)
            delta = (s-r)//4
            unit = delta & -delta
            radius = isqrt(CROSS-1)
            second = sum(1 << (z*z) for z in range(-radius, radius+1)
                         if (z-delta) % (m//4) == 0)
            reduced = signed(delta//unit, m//(4*unit))
            # Check q^(w^2) = q (q^8)^T(w) before taking the unit^2 power.
            lifted = sum(1 << (unit*unit*(8*j+1)) for j in range(CROSS//(unit*unit)+1)
                         if unit*unit*(8*j+1) < CROSS and (reduced >> j) & 1)
            assert second == lifted
            rhs = multiply(multiply(parent, parent), second)
            assert (lhs ^ rhs) & mask == 0
            tested += 1
        assert len({pow(5, j, m) for j in range(m//4)}) == m//4
        print("Signed modulus, cross pairs", m, tested)


def powers():
    mask = (1 << LIMIT)-1
    series = [theta(1, LIMIT)]
    eighth = theta(8, LIMIT)
    for _ in range(7):
        series.append(multiply(series[-1], eighth) & mask)
    left = multiply(series[0], theta(4, LIMIT)) & mask
    return series, left


def classes(series):
    # Pack the eight columns by exponent index, then reduce each dyadic class.
    columns = [value.to_bytes(LIMIT//8, "little") for value in series]
    for k in range(4, 11):
        modulus = 2**k
        largest = 0
        for c in range(1, modulus, 8):
            rows = [sum(((byte >> 1) & 1) << j for j, byte in enumerate(col[c//8::modulus//8]))
                    for col in columns]
            assert rank(rows) == 8
            combinations_by_mask = [0]
            for choice in range(1, 256):
                low = choice & -choice
                bits = combinations_by_mask[choice-low] ^ rows[low.bit_length()-1]
                assert bits
                combinations_by_mask.append(bits)
                first = c+modulus*((bits & -bits).bit_length()-1)
                m = modulus//2
                degree = 8*(choice.bit_length()-1)+1
                assert first <= (m//4)*degree*(m*m-4)//12
                largest = max(first, largest)
        print("k, polynomial/class pairs, largest least exponent", k, 255*(modulus//8), largest)


def cusp_minors(series, left):
    total = terms = shifted = 0
    for k in range(3, 8):
        modulus = 2**k
        roots = {}
        for y in range(1, 2*modulus, 2):
            if y % 5:
                roots.setdefault(5*y*y % modulus, 5*y*y)
        assert len(roots) == modulus//8
        us = sorted(roots.values())
        assert all((left >> u) & 1 for u in us)
        for right in (series[0], series[1], series[0] ^ series[1]):
            vs = []
            for u in us:
                v = -3*u % modulus
                while v < LIMIT and not (right >> v) & 1:
                    v += modulus
                assert v < LIMIT and v % 8 == 1
                vs.append(v)
            # Left and right branch lengths are i and i+1.
            d = 3
            while d//3 <= max(us) or d <= max(vs):
                d *= 3
            check_shift = max(us)+8*(d//3) < LIMIT and max(vs)+8*d < LIMIT
            rows = []
            for i, u in enumerate(us):
                row = 0
                for j, v in enumerate(vs):
                    # Project into the two independent cubic character cosets.
                    # Offsets are multiples of eight. The first two phases are
                    # 1 and omega^8 = 1+omega, encoded by 1 and 3 in F_4.
                    slots = [0, 0]
                    for p, q in ((0, 0), (8, 0), (0, 8)):
                        if p+q and not check_shift:
                            continue
                        a, b = u+p*(d//3), v+q*d
                        if (3*a+b) % modulus == 0 and (left >> a) & (right >> b) & 1:
                            slots[(p+q)//8] ^= 3 if q else 1
                    assert slots[0] == int(i == j)
                    row |= slots[0] << j
                    shifted += slots[1] != 0
                    terms += 1
                rows.append(row)
            assert rank(rows) == modulus//8
            total += 1
    assert shifted
    print("Cusp minors, entries, nonzero first shifts", total, terms, shifted)


def infinity():
    # At the first edge P=1+t_1. At the second P=u^3. The next root has
    # 1+t_2=(P+u^4)/(1+P). Check five successive lifts.
    degree = 96
    mask = (1 << degree)-1
    p = 1 << 3
    for _ in range(5):
        # Solve u^3=p at the branch with u=T+O(T^2), digit by digit.
        u = 2
        for j in range(2, degree-2):
            if ((multiply(multiply(u, u), u) ^ p) >> (j+2)) & 1:
                u ^= 1 << j
        assert (multiply(multiply(u, u), u) ^ p) & mask == 0
        next_p = 0
        rhs = p ^ multiply(p, u)
        for j in range(degree):
            if ((rhs ^ multiply(p, next_p)) >> j) & 1:
                next_p |= 1 << j
        assert next_p % 16 == 8
        assert (multiply(1 ^ p, next_p) ^ rhs) & mask == 0
        p = next_p
    print("Local cube roots at infinity", 5, "precision", degree)


if __name__ == "__main__":
    heights()
    cross_checks()
    terms, left_marks = powers()
    classes(terms)
    cusp_minors(terms, left_marks)
    infinity()
