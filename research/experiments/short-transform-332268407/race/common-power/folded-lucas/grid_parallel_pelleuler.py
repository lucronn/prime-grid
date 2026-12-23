"""A sieve and pooled-storage bound using Euler products of fourth-power residue counts."""

from collections import Counter
from itertools import pairwise
from math import isqrt, prod
from time import process_time

from flint import arb, ctx, fmpq, fmpq_poly, nmod_poly

from grid_parallel_pellcapacity import capacity
from grid_parallel_pellseed import YEAR_BITS
from grid_parallel_pellternary import DEEP_LIMIT as X
from grid_parallel_pellternary import S, T
from grid_strip_holdout import small_primes

PRIMES = tuple(small_primes(X))
# Knots near sin²(i*pi/42), rounded to ten-thousandths.
KNOTS = [
    0,
    56,
    222,
    495,
    869,
    1335,
    1883,
    2500,
    3173,
    3887,
    4626,
    5374,
    6113,
    6827,
    7500,
    8117,
    8665,
    9131,
    9505,
    9778,
    9944,
    10000,
]
CUTOFF = 256


def majorant():
    """Interpolate a one-sided majorant of [x >= 1/4] in exact rationals."""
    assert KNOTS[0] == 0 and KNOTS[-1] == 10000 and 2500 in KNOTS
    assert all(a < b for a, b in pairwise(KNOTS))
    x = fmpq_poly([0, 1])
    poly = fmpq_poly()
    basis = fmpq_poly([1])
    for knot in KNOTS:
        z = fmpq(knot, 10000)
        poly += (int(knot >= 2500) - poly(z)) / basis(z) * basis
        if knot not in (0, 2500, 10000):
            poly -= poly.derivative()(z) / basis(z) * basis * (x - z)
            basis *= x - z
        basis *= x - z
    assert poly.degree() == 40
    for knot in KNOTS:
        z = fmpq(knot, 10000)
        assert poly(z) == int(knot >= 2500)
        if knot not in (0, 2500, 10000):
            assert poly.derivative()(z) == 0
    return poly


POLYNOMIAL = majorant()


def theta_weights():
    """Sum over positive odd a and even b, including both signs of b."""
    weights = Counter()
    radius = isqrt(CUTOFF)
    for a in range(1, radius + 1, 2):
        for b in range(-radius + radius % 2, radius + 1, 2):
            n = a * a + b * b
            if n <= CUTOFF:
                weights[n] += (b % 3 == 0) - (a % 3 == 0)
    return {n: w for n, w in weights.items() if w}


def gaussian_l(sigma):
    """Mellin integral split at one. The theta function is self-dual at scale 6."""
    assert 1 < sigma <= 2
    factor = arb.pi() / 6
    value = arb(0)
    for n, w in theta_weights().items():
        z = n * factor
        value += w * (z.gamma_upper(sigma) / z**sigma + z.gamma_upper(1 - sigma) / z ** (1 - sigma))
    # For n>256 the integral per term is at most 2(2/n + 4/n^2) exp(-n/2).
    tail = 200 * (-arb(CUTOFF) / 2).exp()
    return (value + arb(0, tail)) * factor**sigma / sigma.gamma()


def zeta_products(sigma):
    """Euler products whose first coefficients count the two types of strikes."""
    chi = (sigma.zeta(arb(1) / 3) - sigma.zeta(arb(2) / 3)) / arb(3) ** sigma
    odd = sigma.zeta() * chi * gaussian_l(sigma)
    a, b, c, d = (sigma.zeta(arb(r) / 8) / arb(8) ** sigma for r in (1, 3, 5, 7))
    even = (a + b + c + d) * (a - b + c - d) * (a + b - c - d) * (a - b - c + d)
    return odd, even


def cycle_types(p):
    """Local factors written as products of 1/(1-p^(-r*sigma))."""
    if p == 2:
        return (2,), ()
    even = (1, 1, 1, 1) if p % 8 == 1 else (2, 2)
    if p == 3:
        return (1,), even
    match p % 12:
        case 1:
            odd = (1, 1, 1, 1) if pow(-3, (p - 1) // 4, p) == 1 else (2, 2)
        case 5:
            odd = (4,)
        case 7:
            odd = (1, 1, 2)
        case 11:
            odd = (2, 2)
    return odd, even


def inverse_partials(delta):
    """Remove every Euler factor through X for all arguments simultaneously."""
    odd = [arb(1)] * POLYNOMIAL.degree()
    even = [arb(1)] * POLYNOMIAL.degree()
    for p in PRIMES:
        types = cycle_types(p)
        step = arb(p) ** (-delta)
        z = arb(1) / p
        for i in range(POLYNOMIAL.degree()):
            z *= step
            v = 1 - z
            u = 1 - z * z
            factors = {
                (): 1,
                (1,): v,
                (2,): u,
                (1, 1, 1, 1): v**4,
                (1, 1, 2): v * v * u,
                (2, 2): u * u,
                (4,): u * (1 + z * z),
            }
            odd[i] *= factors[types[0]]
            even[i] *= factors[types[1]]
    return list(zip(odd, even, strict=True))


def gain_bounds(bits, extra=0):
    delta = arb(2) / bits
    values = [arb(21) / X + arb(4 * extra) / ((1 << bits) - 5)] * 2
    for k, factors in enumerate(inverse_partials(delta), 1):
        for i, full in enumerate(zeta_products(arb(1) + arb(2 * k) / bits)):
            tail = full * factors[i]
            assert tail > 1
            values[i] += POLYNOMIAL[k] * tail.log()
    return [v.exp() for v in values]


def dft_control():
    """Evaluate all 36 transform entries in the basis 1, exp(pi*i/3)."""
    units = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]

    def w(a, b):
        return (a % 2 == 1 and b % 2 == 0) * ((b % 3 == 0) - (a % 3 == 0))

    cells = {(a, b): w(a, b) + w(b, a) for a in range(6) for b in range(6)}
    for (u, v), target in cells.items():
        real, other = 0, 0
        for (a, b), weight in cells.items():
            x, y = units[(u * a + v * b) % 6]
            real += weight * x
            other += weight * y
        assert (real, other) == (6 * target, 0)


def euler_controls():
    """Test the local degrees by polynomial division and both full products at two."""
    dft_control()
    partial = [arb(1), arb(1)]
    checks = 0
    for p in PRIMES:
        for i, degrees in enumerate(cycle_types(p)):
            partial[i] *= prod(1 / (1 - arb(p) ** (-2 * d)) for d in degrees)
            if 3 < p <= 4096:
                poly = nmod_poly([(3, 1)[i], 0, 0, 0, 1], p)
                _, factors = poly.factor()
                assert sorted(f.degree() for f, e in factors for _ in range(e)) == list(degrees)
                checks += 1
    assert checks == 1124
    for i, full in enumerate(zeta_products(arb(2))):
        ratio = full / partial[i]
        assert 1 < ratio < (arb(5) / X).exp()
        print("Full to partial ratio at two", ratio.str(15))
    print("DFT entries and quartic checks", 36, checks)


def geometric_capacity(width, bins=121):
    """Independent bound from consecutive bins and the span of each bin."""
    stride = (T + bins - 1) // bins
    alpha = arb(3).log() / arb(2).log()
    penalty = alpha * stride * (stride - 1) / 2
    return sum((width + penalty) / (S + alpha * (1 + i * stride)) ** 2 for i in range(bins))


def reciprocal_capacity(width):
    limit = capacity(width)
    return arb(limit.numerator) / limit.denominator


def main():
    ctx.prec = 240
    ctx.threads = 1
    start = process_time()
    euler_controls()
    base = prod(arb(p) / (p - 1) for p in PRIMES) / arb(2).log()
    assert len(PRIMES) == 23000
    dense_width = (YEAR_BITS + S - 3) // (S - 2)
    # Use only the interior states 1 through s-3 so the initial seed is free.
    windows = S - 3 - 44 + 1
    rational_width = 1 + (45 * YEAR_BITS + windows - 1) // windows
    assert dense_width == 243_027_929_583
    assert rational_width == 10_936_258_279_777 < 2**44
    print(
        "Base constant, dense and rational bit budgets", base.str(15), dense_width, rational_width
    )
    simple = geometric_capacity(dense_width)
    dense = reciprocal_capacity(dense_width)
    rational = reciprocal_capacity(rational_width)
    assert dense < simple
    print("Reciprocal bounds", *(u.str(15) for u in (simple, dense, rational)))
    scenarios = {}
    for bits, extra in ((80, 2**73), (256, 0)):
        odd, even = gain_bounds(bits, extra)
        assert 1 < even < odd
        print("Cutoff and multiplier bounds for odd and even", bits, odd.str(18), even.str(18))
        scenarios[bits] = base * odd

    # Jensen's inequality conditional on the simulated all-failure transcript.
    coin = scenarios[256] / S
    assert 0 < coin < arb("0.000002")
    threshold = (1 - coin) * arb(2).log()
    assert YEAR_BITS // (S * (S - 2)) == 731
    assert (365 * 86400 * 4096 * 10**9) // ((S - 2) * 27_401_922_131) == 14
    for bits, multiplier in scenarios.items():
        single = multiplier / S
        minimum = int((threshold / single).ceil().unique_fmpz())
        assert minimum == {80: 1_425_150, 256: 459_342}[bits]
        print("Cutoff, individual upper bound, minimum tests", bits, single.str(15), minimum)
        print(
            "Individual percent bounds in 14 and 731 tests",
            *(v.str(15) for v in (1400 * single, 73100 * single)),
        )
        for kind, bound in (("geometric", simple), ("dense", dense), ("rational", rational)):
            expected = multiplier * bound
            percent = 100 * (1 - (-expected / (1 - coin)).exp())
            print(
                kind, "mean upper bound and percent upper bound", expected.str(15), percent.str(15)
            )
            assert percent < 50
        # Find the largest whole number of years excluded by this particular bound.
        lo, hi = 1, 1000
        while hi - lo > 1:
            years = (lo + hi) // 2
            if multiplier * reciprocal_capacity(years * dense_width) < threshold:
                lo = years
            else:
                hi = years
        assert lo == {80: 263, 256: 47}[bits]
        assert multiplier * reciprocal_capacity(lo * dense_width) < threshold
        print("Dense write-years ruled out", lo)
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
