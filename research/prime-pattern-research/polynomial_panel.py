"""Exact checks for polynomial_panel.md. Run with python3 -B."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil, factorial, isqrt, prod

from polynomial import tail


N = 1 << 21
LOW = 942856071999328764754674892209731916905054209
HIGH = 1136119556520794264209259743558914178603810817
PANEL = 5_312_089
QUOTA = 1_600_003
BOUND = 234_858_361_249 << 44
DEPTH = Q(81773, 1000)
LN2_UP = Q(7, 10)


def upward(value, places=12):
    scale = 10**places
    integer, digits = divmod(ceil(scale * value), scale)
    return f"{integer}.{digits:0{places}d}"


def boundary_error(degree, disc, exceptional):
    """polynomial.py's log tail bound at the non-dyadic physical cutoff."""
    lower = Q(69, 100) * DEPTH
    upper = LN2_UP * 82
    c = (Q(1, 6) + 2 / lower) * disc + degree
    e = (degree + 1) * (Q(1, 24) + 2 / lower**2)
    integral = 2 * (1 + 1 / lower) * (c + e * (upper + 2))
    signed = (c + e * upper + integral) / isqrt(BOUND)
    return (signed + degree * exceptional / (BOUND * lower)
            + Q(degree**2, 2 * (BOUND - degree)))


def tower_error(k, denominator):
    height = denominator * (512 * (k + 1)**3 * (1 << 150) + 1)
    row_bits = (k * (k + 1) * height).bit_length()
    norm_bits = N * (2 * k - 1) * row_bits
    disc = (21 * N * k + norm_bits) * LN2_UP
    bad = ((2 * denominator).bit_length() + norm_bits) * LN2_UP
    return boundary_error(k * N, disc, bad)


def panel_degrees():
    assert 0 < LOW < HIGH < 2**150
    assert (512 * HIGH).bit_length() * N < 340_000_000
    assert factorial(46) <= 2**196 and factorial(47) > 2**197
    assert 3**256 > (HIGH - LOW) << 255
    for size, cap in ((QUOTA, 8), (4_301_440, 8), (PANEL, 7)):
        integral = []
        integer_valued = []
        for k in range(1, 256):
            spacing = (size - 1) // k
            allowed = (HIGH - LOW) << (k - 1)
            if spacing**k <= allowed:
                integer_valued.append(k)
                if factorial(k) * spacing**k <= allowed:
                    integral.append(k)
        assert integral == list(range(1, 8))
        assert integer_valued == list(range(1, cap + 1))
        print("sample size, integral and integer-valued caps",
              size, max(integral), max(integer_valued))


def general_ceiling(degree, denominator_bits, cut):
    height_bits = 340_000_000 + 3 * (degree + 1).bit_length() + denominator_bits
    row_bits = height_bits + (degree * (degree + 1)).bit_length()
    disc = (2 * degree - 1) * row_bits * LN2_UP
    error = tail(cut, degree, disc, disc)
    # R_0 at B is bounded by using the larger numerator at 82 bits
    # and smaller denominator at 80 bits in polynomial.py's formula.
    lower = Q(69 * 80, 100)
    upper = LN2_UP * 82
    e = Q(1, 24) + 2 / lower**2
    error += (1 + e * upper + 2 * (1 + 1 / lower) * (1 + e * (upper + 2))) / 2**40
    error += tail(cut, 1, 0, 0, rational_only=True) + Q(1, 2 * (BOUND - 1))
    assert 0 < error < 1
    return cut / DEPTH / (1 - error)


def bounds():
    assert BOUND**1000 >= 2**81773 and BOUND < 2**82
    panel_degrees()
    base = boundary_error(N, 21 * N * LN2_UP, 0)
    print("raw cyclotomic absolute log bound", upward(base))
    print("affine excess", upward(Q(N, BOUND - N), 24))
    for k, denominator in ((7, 1), (8, factorial(8)), (46, 1)):
        error = tower_error(k, denominator)
        assert error + base < Q(9, 1000)
        print("degree, denominator, log bound, absolute and relative ceilings",
              k, denominator, upward(error), upward(1 / (1 - error)),
              upward(1 / (1 - error - base)))
    forecast = Q("1.781072417990198") * 82 / 333_192_839
    generous = 15 * forecast / (1 - tower_error(46, 1) - base)
    print("15 jobs at scaled model rate", upward(generous))
    for degree, denominator_bits, cut in (
        (2**24, 0, 114),
        (PANEL - 1, 23 * (PANEL - 1), 112),
        (2**80, 80 * 2**80, 346),
    ):
        result = general_ceiling(degree, denominator_bits, cut)
        assert result < 5
        print("degree, denominator bits, cutoff, absolute ceiling",
              degree, denominator_bits, cut, upward(result))
    mandatory = Q(PANEL * 340_000_000, BOUND) / DEPTH
    assert mandatory < Q(5346, 10**15)
    print("mandatory numerator loss", upward(mandatory, 18))


def interpolation_check():
    """Expand Lagrange polynomials directly at the minimizing node."""
    domain = (-10**12, -101, -3, -1, 0, 1, 2, 7, 85, 10**12)
    count = 0
    for size in range(2, 7):
        for xs in combinations(domain, size):
            products = [prod(x - y for y in xs if y != x) for x in xs]
            origin = xs[min(range(size), key=lambda j: abs(products[j]))]
            for x, divisor in zip(xs, products):
                coeff = [1]
                for y in xs:
                    if y != x:
                        shifted = [a * (origin - y) for a in coeff] + [0]
                        coeff = [a + b for a, b in zip(shifted, [0] + coeff)]
                assert sum(map(abs, coeff)) <= size**2 * abs(divisor)
                count += 1
    print("expanded basis polynomials", count)


def small_primes():
    return [p for p in range(3, 128, 2)
            if all(p % j for j in range(3, isqrt(p) + 1, 2))]


def tower_check():
    """Check quadratic relative discriminants against simultaneous roots."""
    total = repeated = 0
    for q in small_primes():
        for n in (2, 4, 8):
            for a, b, c, denominator in (
                (1, 1, 3, 1), (2, -3, 1, 1), (3, 2, -5, 2), (5, 7, 1, 2)
            ):
                if a % q == 0:
                    continue
                norm = (b*b - 4*a*c)**n + (4*a*denominator)**n
                common = any((2*a*x + b) % q == 0 and
                             (pow(a*x*x + b*x + c, n, q) + denominator**n) % q == 0
                             for x in range(q))
                assert common == (norm % q == 0)
                total += 1
                repeated += int(common)
    assert 0 < repeated < total
    print("quadratic discriminant checks, repeated roots", total, repeated)


def sparse_check():
    """Construct one odd CRT coefficient, then enumerate the altered roots."""
    nodes = range(6)

    def original(x):
        return 1 + (2*x)**4

    def vanishing(x):
        return prod(x - j for j in nodes)

    primes = [q for q in small_primes() if q > 13]
    u, modulus = 1, 2
    for q in primes:
        forbidden = {(-original(x) * pow(2 * vanishing(x), -1, q)) % q
                     for x in range(q) if vanishing(x) % q}
        allowed = next(v for v in range(q) if v not in forbidden)
        u += modulus * (((allowed - u) * pow(modulus, -1, q)) % q)
        modulus *= q

    def altered(x):
        return original(x) + 2 * u * vanishing(x)

    assert u % 2 and all(original(x) == altered(x) for x in nodes)
    old_count = new_count = changed = 0
    for q in primes:
        old = {x for x in range(q) if original(x) % q == 0}
        new = {x for x in range(q) if altered(x) % q == 0}
        assert new == old.intersection({j % q for j in nodes})
        old_count += len(old)
        new_count += len(new)
        changed += int(old != new)
    assert 0 < new_count < old_count
    print("sparse primes, old roots, forced roots, changed primes, u",
          len(primes), old_count, new_count, changed, u)


if __name__ == "__main__":
    bounds()
    interpolation_check()
    tower_check()
    sparse_check()
