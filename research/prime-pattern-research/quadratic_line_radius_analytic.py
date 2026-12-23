"""Dyadic secants and a two-variable determinant for low-coordinate guesses."""

from collections import Counter
from itertools import product
from math import gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz_mat

from quadratic_line_proth_fold import K_BITS, X_BITS
from quadratic_line_radius import H as WHEEL_BITS
from quadratic_line_radius_affine_prefix import points
from quadratic_section import solve_h


INDEX = K_BITS-WHEEL_BITS-36
PREFIX = 4*K_BITS//3
WINDOWS = ((INDEX, 61_719_650, 2**21), (4096, 3128, 25_000), (8192, 6256, 25_000))


def valuation(value, limit):
    return min(limit, (value & -value).bit_length()-1) if value else limit


def unit_formulas(bits, matrix, exhaustive, stats):
    n = 1 << bits
    a, b, c, d = matrix
    delta = a*d-b*c
    units = {}
    for i in range(n):
        top, bottom = a*i+b, c*i+d
        common = gcd(n, bottom)
        if common == 1:
            units[i] = top*pow(bottom, -1, n) % n
        if exhaustive:
            matches = [z for z in range(n) if (z*bottom-top) % n == 0]
            assert len(matches) == (0 if top % common else common)
            if matches:
                reduced = n//common
                base = top//common*pow(bottom//common, -1, reduced) % reduced
                assert matches == list(range(base, n, reduced))
            stats["congruences"] += 1
            stats["all solutions"] += len(matches) == n
            stats["singular empty"] += not matches
    if not units:
        assert c % 2 == d % 2 == 0
        return
    start = c % 2
    assert len(units) == n >> start
    loss = valuation(c, bits)+valuation(delta, bits)
    depth = min(bits-1, max(start, (bits-loss)//2))
    for power in range(start, depth+1):
        step = 1 << power
        for r in range(step):
            if r not in units:
                continue
            denom = c*r+d
            slope = delta*pow(denom*(denom+c*step), -1, n) % n
            tangent = delta*pow(denom**2, -1, n) % n
            good = linear = True
            for i in range(r, n, step):
                diff = units[i]-units[r]
                good &= (diff-slope*(i-r)) % n == 0
                linear &= (diff-tangent*(i-r)) % n == 0
                j = (i-r)//step
                assert ((diff-slope*(i-r))*denom*(denom+c*step)*(c*i+d)
                        +step**2*c*delta*j*(j-1)) % n == 0
                stats["secants"] += 1
            assert good == (power == depth)
            stats["tangent failures"] += good and not linear
    if exhaustive:
        best = max(sum((s*i+r-z) % n == 0 for i, z in units.items())
                   for s, r in product(range(n), repeat=2))
        assert best == n >> depth
        stats["affine menus"] += 1


def secant_checks():
    stats = Counter()
    for bits in (2, 3):
        for matrix in product(range(1 << bits), repeat=4):
            unit_formulas(bits, matrix, True, stats)
    examples = ((1, 0, 2, 1), (7, 5, 4, 3), (1, 3, 1, 2), (0, 0, 2, 3),
                (7, 3, 7, 3), (6, 4, 2, 2), (1, 1, 0, 7))
    for bits in range(4, 9):
        for matrix in examples:
            unit_formulas(bits, matrix, False, stats)
    assert stats["tangent failures"] and stats["all solutions"]
    print("Unit and singular controls", dict(stats))


def small_weights(n, first, second):
    return sorted((first*a+second*b, a, b) for a in range(n) for b in range(n))[:n]


def moments():
    count = 0
    for n, a, b in product((1, 2, 4, 8, 9, 16, 18, 25), range(1, 10), range(1, 11)):
        cells = small_weights(n, a, b)
        weight = sum(v for v, _, _ in cells)
        # Two triangle comparisons, squared only after all quantities are positive.
        assert 9*weight**2 <= 8*a*b*n**3
        assert 9*(2*weight+n*(a+b))**2 >= 32*a*b*n**3
        assert cells[-1][0]**2 <= 2*a*b*n
        count += 1
    print("Weighted triangle checks", count)


def det_value(rows, indices):
    values = [[i**a*y**b*x**c for _, a, b in indices for c in (0, 1)] for i, y, x in rows]
    return int(fmpz_mat(values).det())


def lift_x(i, y, precision):
    width = 2**9
    target = (width-1)**2-width*(1+2*i)**2-8*y*y
    x = 1+4*solve_h(0, 2, (target-1)//8, 1 << precision)
    assert x % 4 == 1 and (x*x-target) % (1 << precision) == 0
    return x


def determinant_checks():
    stats = Counter()
    random = Random(20261218)
    for d, s, h in product((2, 3), (2, 5, 9), (6, 11, 17)):
        n = 2*d*d
        indices = small_weights(d*d, 8, 17)
        cost = sum(v for v, _, _ in small_weights(n, s, h))
        for rep in range(4):
            good, broken, mixed = [], [], []
            for k in range(n):
                i = rep+(random.randrange(1 << 14) << s)
                f = (2*i+1)*pow(4*i+1, -1, 1 << h)
                y = f % (1 << h)+(random.randrange(1 << 16) << h)
                x = lift_x(i, y, cost+5)
                good.append((i, y, x))
                mixed.append((i, y, x if k % 2 else -x))
                other = random.randrange(1, 1 << 16, 2)
                broken.append((i, other, lift_x(i, other, cost+5)))
            det = det_value(good, indices)
            assert det % (1 << cost) == 0
            stats["nonzero"] += det != 0
            stats["dyadic checks"] += 1
            stats["irregular failures"] += det_value(broken, indices) % (1 << cost) != 0
            stats["double sign failures"] += det_value(mixed, indices) % (1 << cost) != 0
    assert stats["nonzero"] and stats["irregular failures"] and stats["double sign failures"]
    print("Determinant controls", dict(stats))


def coordinate_checks():
    stats = Counter()
    for k, wheel, t in product((3, 6), (1, 7), (1, 3, 5, 7)):
        width = 2*4**k
        h = 2**(4*k//3)
        for u, x, y in points(width, wheel*t):
            i = (u-1)//2
            norm = (width-1)**2-width*(wheel*t*u)**2
            assert x % 4 == 1 and x*x+8*y*y == norm
            assert (x-1)//4 % h == solve_h(y, 2, (norm-1)//8, h)
            signed_y = y if y % 4 == 1 else -y
            assert (signed_y-1)//4 % h == solve_h(0, 2, (norm-x*x-8)//64, h)
            for slope, c in ((1, 2), (3, 0), (7, 8)):
                b = (y*(1+c*i)-slope*i) % h
                assert (slope*i+b)*pow(1+c*i, -1, h) % h == y % h
                stats["planted formulas"] += 1
            stats["points"] += 1
    print("Coordinate inversions", dict(stats))


def gap_lower(a, b):
    # A lower bound for sqrt(a) - sqrt(b/2) on a fixed-point grid.
    scale = 2**32
    lower = isqrt(a*scale**2)
    upper = isqrt(b*scale**2//2)+1
    return lower-upper, scale


def target():
    assert PREFIX == 110_730_944 and INDEX == 82_292_722
    assert (PREFIX-1)//2 == 55_365_471
    for w, s, d in WINDOWS:
        residual = w-s
        prime_bits = residual//2+8
        assert residual % 2 == 0 and prime_bits >= 492
        n = 2*d*d
        assert n < 2**50
        gap, scale = gap_lower((s-6)*(PREFIX-6), w*X_BITS)
        margin = (8*d*gap)//(3*scale)-s-PREFIX-X_BITS-100
        assert margin > 30_000_000
        assert 2*d*d*X_BITS < s*(2**23-1)**2
        # Removing v low bits at a singular cylinder reduces the real input height too.
        degree = 1 if w == INDEX else 128
        assert X_BITS*(PREFIX-6-degree*residual) > 2*(s-6)*degree**2*w
        assert (X_BITS+64)*2**(24+48) < 2**100
        assert prime_bits*2**92 > 2**100
        assert prime_bits+2 < 2**24
        nested = 2**24-1
        secondary = prime_bits*(2*nested+1)-residual*nested-X_BITS-50
        assert secondary > 100_000_000
        saving = residual-prime_bits-167-23
        assert saving == {INDEX: 10_286_338, 4096: 286, 8192: 770}[w]
        print("Window, low bits, surface margin, curve margin, regular saving",
              w, s, margin, secondary, saving)
    # A polynomial quotient has at most e·(w-s) exceptional families of disks.
    assert INDEX-61_719_650 < 2**25 and 4096-3128 < 2**10 and 8192-6256 < 2**11
    assert INDEX < 2**27
    shifted = INDEX-61_719_650-20_000_000
    assert shifted//2-8-167-23 == 286_338
    level = 452
    fallback = arb("9.636613")/(arb(".3115")*(level-20)*arb(2).log())
    endpoint = arb(2)**(2*level-968)*(1+level*arb(2).log())**2
    assert fallback+endpoint+arb(2)**-59 < arb(".103314")
    print("Fallback with 968 hidden bits", (fallback+endpoint).str(12))


def root_disks():
    """Compare exact quotient series against direct reduction near integer roots."""
    stats = Counter()
    for pole, zero in product(range(3), range(3, 6)):
        for center in range(1, 65):
            if center in (pole, zero):
                continue
            denom = center-pole
            numerator = center-zero
            e = valuation(denom, 16)
            if valuation(numerator, 16) < e:
                continue
            depth = max(e, valuation(numerator, 16))
            modulus = 2**20
            base = (numerator >> e)*pow(denom >> e, -1, modulus)
            for step in (1, 3, 5):
                change = step << (depth+4)
                actual = ((numerator+change) >> e)*pow((denom+change) >> e, -1, modulus)
                a = valuation(numerator, 16)
                top = 1+(change >> a)*pow(numerator >> a, -1, modulus)
                ratio = -(change >> e)*pow(denom >> e, -1, modulus)
                series = sum(pow(ratio, j, modulus) for j in range(5))
                assert (actual-base*top*series) % modulus == 0
                stats["root disks"] += 1
                stats["nonunit"] += e > 0
                stats["depth loss"] += (actual-base) % (1 << (depth+4)) != 0
    assert stats["nonunit"] and stats["depth loss"]
    print("Normalized pole controls", dict(stats))


if __name__ == "__main__":
    secant_checks()
    moments()
    determinant_checks()
    coordinate_checks()
    root_disks()
    with ctx.workprec(128):
        target()
