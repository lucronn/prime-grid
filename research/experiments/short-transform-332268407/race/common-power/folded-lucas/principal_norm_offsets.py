"""Exact checks for rational cyclotomic norms on shifted binary grids."""

from itertools import product
from math import comb, factorial
from time import process_time

from flint import fmpz, fmpz_poly

from principal_norm_pool import cofactor, times
from proth_diffusion_cm import cm_mask
from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_band import selected


def bound(d, r, shifts, degree, bits, scope=1 + 193 * (3 * COUNT)):
    """Sufficient exclusion threshold for m, using the determinant expansion."""
    slots = r * comb(shifts + degree, shifts)
    mass = scope * factorial(d) * slots**d
    height = (mass - 1).bit_length() + d * bits
    rounding = 0 if r == 1 else d - 1
    return r * (shifts + 1) * (d * degree)**shifts * (height + rounding)


def last_excluded(cost):
    low, high = 0, EXPONENT
    while high - low > 1:
        middle = (low + high) // 2
        if cost(middle) < EXPONENT:
            low = middle
        else:
            high = middle
    assert cost(low) < EXPONENT <= cost(high)
    return low


def table():
    for s in range(4):
        width = last_excluded(lambda b: bound(32, 1, s, 1, b))
        length = last_excluded(lambda r: bound(32, r, s, 1, 64))
        degree = last_excluded(lambda L: bound(32, 1, s, L, 64)) if s else None
        print("shifts, max width, max grid, max degree", s, width, length, degree)
    assert bound(32, 1, 3, 1, 72) < EXPONENT <= bound(32, 1, 3, 1, 73)
    assert bound(32, 1, 1, 2033, 64) < EXPONENT <= bound(32, 1, 1, 2034, 64)


def conic_sweep():
    """All signed coordinates, one free offset and two grid slots, c=1."""
    k = 5
    limit = bound(2, 2, 1, 1, 1, 1 + (1 + k))
    signed = list(product((-1, 0, 1), repeat=4))
    wins = covered = checked = 0
    for m in (3, 5, 7, 9, 11, limit + 1, limit + 3, limit + 31):
        n = 1 + (k << m)
        for j in (1, 3, 6):
            grid = m * j // 2
            for u in range(m):
                # Exponents 0, u, floor(m*j/2), u + floor(m*j/2).
                row = {a + (b << u) + (c << grid) + (v << (u + grid))
                       for a, b, c, v in signed}
                squares = {x*x for x in row}
                norms = {x + y for x in squares for y in squares}
                ratios = len(norms) * (len(norms) - 1)
                checked += ratios
                matches = {b for b in norms if b and n*b in norms}
                if m > limit:
                    assert not matches, (m, j, u, matches)
                    covered += ratios
                else:
                    wins += len(matches)
    assert wins > 0
    print("Gaussian threshold, ratios, covered, matches below", limit, checked, covered, wins)


def cyclotomic_sweep():
    """Compare two norm implementations and check a planted ratio in degree 32."""
    d = 32
    modulus = fmpz_poly([1] + [0] * (d - 1) + [1])

    def norm(a):
        value = int(modulus.resultant(fmpz_poly(a)))
        assert value == cofactor(a)[0]
        return value

    witnesses = [
        (7, 62, 1, True, {0: 1, 1: 1, 3: -1}),
        (9, 386, 1, False, {0: 1, 1: 1, 2: 1, 5: -1, 23: -1}),
        (9, 386, 193, False, {0: 1, 1: 1, 2: -1, 6: -1, 17: -1}),
    ]
    count = 0
    for m, k, c, prime, coefficients in witnesses:
        n = 1 + (k << m)
        assert bool(fmpz(n).is_prime()) == prime == (pow(3, n // 2, n) == n - 1)
        generator = [coefficients.get(i, 0) for i in range(d)]
        assert norm(generator) == c * n
        for j, u in product((1, 2, 5, 11), (1, 3, 8, 23)):
            grid = j * m // 3
            # Use a denominator in the field, not just a rational integer.
            b = [0] * d
            b[0], b[1], b[4], b[9] = 1, 1 << u, 1 << grid, -(1 << (grid + u))
            a = times(generator, b)
            assert norm(a) == c * n * norm(b) != 0
            count += 1
    print("degree-32 planted ratios", count)


if __name__ == "__main__":
    start = process_time()
    mask = cm_mask()
    assert not any(selected(mask, t) for t in special_multipliers())
    table()
    conic_sweep()
    cyclotomic_sweep()
    print("CPU seconds", round(process_time() - start, 3))
