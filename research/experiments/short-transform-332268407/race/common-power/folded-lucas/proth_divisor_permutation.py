"""Check the power-map sampling bounds for the odd-prime unit test."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, prod

from proth_divisor_band import SURVIVORS
from proth_divisor_order import M, WIDTH, family


def small_permutations():
    # 16 * h + 1 at h = 1, 7, 11. Only the middle input has p=7 torsion.
    r = 113
    n = 17*r*177
    cofactor = n//r
    lift = cofactor*pow(cofactor, -1, r)
    units = [x for x in range(n) if gcd(x, n) == 1]
    assert len(units) == 207_872
    tags = Counter(x % 256 for x in units)
    for p, index in ((7, 7), (11, 1)):
        real = [pow(x, p, n) for x in units]
        assert set(Counter(real).values()) == {index}
        if p == 7:
            # Replace one CRT coordinate by the cube permutation.
            control = [(y+lift*(pow(x, 3, r)-y)) % n for x, y in zip(units, real)]
            assert len(set(control)) == len(units)
        projected = Counter(y % 256 for y in real)
        gap = Fraction(sum(abs(tags[a]-projected[a]) for a in tags), 2*len(units))
        print("Exponent, full image size, low-byte TV:", p, len(set(real)), gap)
        assert gap == (Fraction(155, 14848) if p == 7 else 0)


def character_checks():
    """Check moments with repeated roots and deliberate input/output overlaps."""
    r = 113
    residues = {x*x % r for x in range(1, r)}
    sign = [0]+[1 if x in residues else -1 for x in range(1, r)]
    shifts = [1, 2, 3, 8, 27]
    tests = 0
    for degrees in ((1, 3, 5), (1, 7, 11)):
        # Unshifted factors all have the same character on account of odd degree.
        rows = [(1, sign)]
        for degree in degrees:
            for a in shifts:
                rows.append((degree, [sign[(pow(x, degree, r)-a) % r] for x in range(r)]))
        for size in range(1, 7):
            for chosen in combinations(rows, size):
                orders, values = zip(*chosen)
                total = sum(prod(row) for row in zip(*values))
                assert total**2 <= (sum(orders)-1)**2*r
                tests += 1
    print("Nonconstant joint character moments:", tests)


def bounds():
    p_bits = max(p.bit_length() for p in family())
    root_exponent = (M+124)//2
    probes = 160_000_000
    assert p_bits == 125 and probes < 1 << 28
    # At one leaf there are <= 2^28 factors of degree < 2^125.
    # Include either map, the missing x=0, zeros and both signs of the difference.
    loss_bits = 28+p_bits+5
    controls = [k for k in range(3, 104, 2) if all(k % d for d in range(2, k))]
    assert len(controls) == WIDTH and max(controls) < min(family())
    exponent = probes+loss_bits+SURVIVORS.bit_length()+32-root_exponent
    assert exponent == -6_096_256
    print("Full transcript TV less than 2^", exponent)
    # Even the image modulo a single hit prime has at least 2^M elements.
    assert M % 2 == 0
    print("Draws needed to reach 50% repeat probability exceed 2^", M//2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    small_permutations()
    character_checks()
    bounds()
