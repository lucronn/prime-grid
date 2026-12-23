"""Check short cubic substitutions and projections on small prime grids."""

from itertools import product
from math import gcd, lcm, prod

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx

from grid_parallel_pelldiskmiddenserectmark import panel, shared


def depth_bounds():
    # D > (3/2) * 2^k. The inequalities below use this weaker bound.
    k = 332_192_812
    log2_three = arb(3).log() / arb(2).log()
    assert 166_096_406 + 104_795_165 * log2_three > k + log2_three - 1
    overhead = 32 + 64
    print("Minimum depths, either conjugate / Frobenius / primitive zero")
    print(k - overhead - 1, k - overhead, k - overhead + 1)


def rotation_counts(p):
    """Enumerate all irreducibles, comparing the rotation to both conjugates."""
    ring = fmpz_mod_poly_ctx(p)
    x = ring.gen()
    omega = next(w for w in range(2, p) if pow(w, 3, p) == 1)
    inv_three = pow(3, -1, p)
    total = forward = reverse = 0
    for c0, c1, c2 in product(range(p), repeat=3):
        h = ring([c0, c1, c2, 1])
        if not h.is_irreducible():
            continue
        total += 1
        shift = c2 * inv_three % p
        turn = (x + shift) * omega - shift
        first = x.pow_mod(p, h)
        second = first.pow_mod(p, h)
        assert turn != x
        hit = h.compose_mod(turn, h).is_zero()
        assert hit == (turn == first or turn == second)
        assert hit == ((3 * c1 - c2**2) % p == 0)
        # If either conjugate is affine in x, the orbit is a rotation.
        assert hit == (first.degree() == 1) == (second.degree() == 1)
        forward += turn == first
        reverse += turn == second
    assert total == (p**3 - p) // 3
    assert forward == reverse == p * (p - 1) // 3
    assert (p + 1) * (forward + reverse) == 2 * total
    assert forward * (p**3 - p) <= total * (p**2 + p + 2)
    print(p, total, forward, reverse)


def check_local_rotation(a, b, records):
    for i, j, n in records:
        t = (3 ** ((b + 4 * j - 1) // 2)) << ((a + 4 * i) // 2)
        assert n == 1 + 3 * t**2
        omega = (3 * t - 1) * pow(2, -1, n) % n
        assert (omega**2 + omega + 1) % n == 0
        ring = fmpz_mod_poly_ctx(n)
        x = ring.gen()
        h = (x - 2) ** 3 - 5
        turn = 2 + omega * (x - 2)
        assert h.compose_mod(turn, h).is_zero()


def check_specializations():
    # Every displayed power of a has degree below 101 in these controls.
    ring = fmpz_mod_poly_ctx(101)
    x = ring.gen()
    checks = 0
    for n in range(3, 32, 2):
        for a in range(101):
            values = (
                a**n - a,
                a ** ((3 * n - 1) // 2) - a ** ((n + 1) // 2),
                a ** (3 * n - 2) - a ** (2 * n - 1),
            )
            for i, value in enumerate(values):
                h = x**3 - a * x**i
                defect = h.compose_mod(x.pow_mod(n, h), h)
                assert defect == (value % 101) * x**i
                checks += 1
    print("Coordinate checks", checks)


def auxiliary_collision(a, b):
    records = panel(a, b, 6)
    check_local_rotation(a, b, records)
    composites = [row for row in records if not fmpz(row[2]).is_prime()]
    assert len(composites) == 8
    modulus = prod(n for _, _, n in composites)
    auxiliary = lcm(*range(1, 257), 2**64)
    assert gcd(auxiliary, modulus) == 1 and auxiliary + 1 < modulus
    ring = fmpz_mod_poly_ctx(modulus)
    residues = []
    for constant in (1, 1 + auxiliary):
        h = [constant, 0, 0, 1]
        defects = shared(ring, composites, h)
        for (_, _, n), defect in zip(composites, defects, strict=True):
            assert defect == ring([constant - pow(constant, n, modulus)])
        residues.append(prod(int(e[0]) for e in defects) % modulus)
        reduced_h = [v % auxiliary for v in h]
        assert all(
            e.is_zero()
            for e in shared(fmpz_mod_poly_ctx(auxiliary), composites, reduced_h)
        )
    assert residues[0] == 0 and gcd(residues[1], modulus) == 1
    print(
        a,
        b,
        len(records),
        len(composites),
        modulus.bit_length(),
        auxiliary.bit_length(),
    )


if __name__ == "__main__":
    ctx.threads = 1
    depth_bounds()
    print("p, irreducibles, forward hits, reverse hits")
    for prime in (7, 13, 19, 31, 37):
        rotation_counts(prime)
    check_specializations()
    print("a, b, labels, composites, product bits, auxiliary bits")
    for origin in ((22, 13), (74, 45)):
        auxiliary_collision(*origin)
