"""Independent small-residue exclusion for the published long-run window."""

from math import isqrt
from time import process_time

from grid_sphere_threestay import G, K, Window

# Only low residues and two scaled real floors enter this second test.
BASE = Window(
    3**54,
    1079925921408299791586519,
    16202233921301076248525633,
    15192539330072794894016128,
    33875834288878498282284191,
    4826183468169462015700011,
    3739789527154715512844,
    2436148513791321400581,
    1,
)


def audit(base):
    assert base == BASE and G == 69863458 and K - G == 34931735
    assert G % 2 == 0
    mod = 3**18
    # A valid prefix or suffix has at most one nonzero short contribution mod 3^18.
    possible = {0}
    for height in range(9):
        for multiplier, bound in ((5, isqrt(5 * 9**height // 2)), (2, 3**height)):
            for coord in range(1, bound + 1):
                if coord % 3:
                    possible.add(multiplier * 9**height * pow(coord, -2, mod) % mod)
    # A shallower target fixes P only through its first 19 trits. Dividing
    # by a power of three loses one trit per factor in P, even in D/P².
    precision = 19
    short_sets = {3**n: {v % 3**n for v in possible} for n in range(1, precision)}
    # Use the enclosing square and allow every coordinate parity.
    radius = 5 * 3 ** (2 * K - 3 * G)
    assert radius < 1631**2
    assert 0 <= base.floor_x < 2**72 and 0 <= base.floor_y < 2**72
    width = 1632
    a, b = base.a, base.b
    c0 = (base.u**2 + 2 * base.v**2) % base.modulus
    du, dv = pow(a, -1, base.modulus), pow(b, -1, base.modulus)
    assert (2 * (a * base.u + 2 * b * base.v) - du) % base.modulus == 0
    assert (4 * (a * base.v - b * base.u) - dv) % base.modulus == 0
    count = integral = 0
    for r in range(-width, width + 1, 3):
        col_p = base.p + b * r
        col_c = c0 + du * r
        for s in range(-width, width + 1, 3):
            count += 1
            p = (col_p - a * s) % (3**precision)
            d = (2 * p * p - col_c - dv * s) % base.modulus
            assert p % mod and d % mod
            # Compute D/P² whenever integral, without predicting the run position.
            known = 3**precision
            while p % 3 == 0 and d % 9 == 0:
                p //= 3
                d //= 9
                known //= 3
            if p % 3:
                integral += 1
                assert d * pow(p, -2, known) % known not in short_sets[known]
    print(
        "Independent square check, integral ratios, admissible residues",
        count,
        integral,
        len(possible),
    )


if __name__ == "__main__":
    start = process_time()
    audit(BASE)
    print("CPU", process_time() - start)
