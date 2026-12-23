"""Bound the full local multiplier using affine plane sections and test Fermat grids."""

from itertools import product
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat
from gmpy2 import jacobi, powmod, primorial

from grid_eisenstein_slice import prime_range

BASE = 2**26
DEGREES = (4, 6, 12, 24, 60)


def mertens(x, sign):
    lx = arb(x).log()
    return arb.const_euler().exp() * (lx + sign / (5 * lx))


def sqrt_tail(x):
    """Upper bound for the sum of 1/((p-1) sqrt(p)) above x."""
    return arb("2.766") * (1 + 1 / arb(x)) / (arb(x).sqrt() * arb(x).log())


def general():
    d = 2**29
    j = 118
    x = 2**j
    # Degrees and heights of one nonzero evaluated plane certificate.
    rows = d**2 + 5 * d
    degree = d * (rows + 1)
    assert degree < 2**88 and 3 * degree < 2**90
    specialized_bits = (258 + 90) * d
    factor_bits = specialized_bits + d * (d + 1)
    assert d * (d + 1) < 2**59 and 2 * d <= 2**30
    assert rows * (factor_bits + 59 + 30) < 2**117
    exceptional = arb(2**117) / j + 2**78
    tail = d**2 * sqrt_tail(x) + (2**88 + 2 * d**2 + exceptional) / x
    bound = mertens(x, 1) * tail.exp()
    ratio = bound / mertens(BASE, -1)
    assert bound < arb("148.795") and ratio < arb("4.639")
    probability = arb("148.795") / (99_999_999 * arb(10).log())
    independent = (arb("0.5").log() / (1 - probability).log()).ceil()
    union = (arb("0.5") / probability).ceil()
    print(
        "general, relative, independent minimum, union minimum",
        bound.str(12),
        ratio.str(12),
        independent,
        union,
    )


def concrete(d):
    log_bound = (d - 1) * (d - 2) * sqrt_tail(BASE) + arb(d - 1) / BASE
    print("degree and multiplier bound", d, log_bound.exp().str(11))


def matrix_rank(f, d, p):
    """Rank of f(g_y-h_x)-g f_y+h f_x on polynomials of degree below d."""
    output = {(i, j) for i in range(2 * d - 1) for j in range(2 * d - 1 - i)}
    indices = {pair: k for k, pair in enumerate(sorted(output))}
    columns = []
    for axis in (0, 1):
        for i in range(d):
            for j in range(d - i):
                col = [0] * len(indices)
                for (a, b), c in f.items():
                    if axis == 0 and j + b:
                        col[indices[i + a, j + b - 1]] += (j - b) * c
                    if axis == 1 and i + a:
                        col[indices[i + a - 1, j + b]] += (a - i) * c
                columns.append(col)
    return nmod_mat(columns, p).rank()


def finite_fields():
    counts = ranks = 0
    for p in prime_range(5, 103):
        for d in (2, 3, 4, 6, 12, 24):
            if d >= p or d % p == 0:
                continue
            # Test the smooth projective Fermat curve and remove infinity.
            c = pow(2, 14 * d, p)
            powers = [pow(x, d, p) for x in range(p)]
            affine = sum(
                (1 + c * (x + y)) % p == 0 for x, y in product(powers, repeat=2)
            )
            infinity = powers.count(p - 1)
            assert (affine + infinity - p - 1) ** 2 <= (d - 1) ** 2 * (d - 2) ** 2 * p
            counts += 1
            if d <= 6 and p > 2 * d**2:
                f = {(0, 0): 1, (d, 0): c, (0, d): c}
                assert matrix_rank(f, d, p) == d * (d + 1) - 1
                # x^d + y^d has d distinct linear factors over the algebraic closure.
                del f[0, 0]
                assert matrix_rank(f, d, p) <= d * (d + 1) - d
                ranks += 2
    print("affine counts and rank checks", counts, ranks)


def box(d, shift, side, center):
    """Check uniqueness by separation and ensure an odd Proth multiplier."""
    assert shift % 2 == 0 and d >= 4
    assert 6 * d * (6 * center) ** (d - 1) > (6 * side) ** d
    assert (6 * side) ** d + (6 * (center + side) + 1) ** d < 1 << min(shift, 4096)


def reduced():
    wheel = int(primorial(4096))
    side = 64
    center = 1024
    for d in DEGREES:
        shift = 14 * d
        box(d, shift, side, center)
        survivors = hits = 0
        for i, j in product(range(side), repeat=2):
            k = (6 * i) ** d + (6 * (center + j) + 1) ** d
            n = 1 + (k << shift)
            assert n % 12 == 5 and k % 2 == 1
            if gcd(n, wheel) != 1:
                continue
            survivors += 1
            passed = powmod(3, (n - 1) // 2, n) == n - 1
            if d <= 6:
                assert passed == bool(fmpz(n).is_prime())
            if passed:
                other = next(a for a in range(5, 512, 2) if jacobi(a, n) == -1)
                assert pow(other, (n - 1) // 2, n) == n - 1
                hits += 1
        print(
            "degree, candidates, survivors, proven primes", d, side**2, survivors, hits
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    general()
    for degree in DEGREES:
        box(degree, 332_192_810, 8192, 2**22)
        concrete(degree)
    finite_fields()
    reduced()
    print("CPU seconds", round(process_time() - start, 3))
