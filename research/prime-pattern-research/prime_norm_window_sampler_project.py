"""One-sided random polynomial for the no-hit test on miniature Boolean rows."""

from itertools import product

from flint import arb, ctx

from prime_norm_window_sampler import calendar
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_cubicgate import PLANS, minorant, selection_bound
from prime_norm_window_sampler_join import subset_transform
from prime_norm_window_sampler_mix import LIMIT, MESH, SCALE, bounds
from prime_norm_window_sampler_occupancy import V_MIN, interval

SLOTS = 2**26
LEVEL = 31_000_000
CHUNK = 10
BITS = 26


def certify():
    plan, = [row for row in PLANS if row[1] == SLOTS]
    proofs, n, intercept, slope = plan
    assert minorant(proofs, intercept, slope) > 0
    base, mixed, lo, _ = selection_bound(*plan)
    table = bounds()
    two = arb(2)

    def net(h, optimistic=False):
        cell = LIMIT*MESH//h
        error = 0 if optimistic else arb(int(table[cell-MESH]))/SCALE
        a = h*two.log()
        rate = (1+error)*(-arb.const_euler()).exp()/(arb(V_MIN)*a*(1-1/(2*a*a)))
        rate += two**(LIMIT+90-START_BITS)
        return base+mixed*n*(rate-lo+two**-180)

    # Even with zero relative error, earlier cells fail. Test both remaining
    # cells separately as the piecewise error bound can jump at the boundary.
    early = LIMIT*MESH//7409
    prior = LIMIT*MESH//7408
    crossing = 30_272_195
    assert net(early, optimistic=True) < arb(".5")
    assert net(prior) < arb(".5")
    assert LIMIT*MESH//(prior+1) == LIMIT*MESH//crossing == 7407
    assert net(crossing-1) < arb(".5") < net(crossing)
    print("earlier cells end, adjacent, exact at 31M", early, prior,
          *map(float, (net(crossing-1), net(crossing), net(LEVEL))))

    chunks = (LEVEL+CHUNK-1)//CHUNK
    degree = chunks*(2**CHUNK-1)
    error = degree*two**-64+two**-BITS
    eligible = interval(26)[1]
    unweighted = net(LEVEL)+mixed*n*error
    floor = net(LEVEL)+mixed*n*error*eligible
    assert floor > unweighted > arb(".5")
    print("chunks, total degree, collision bound, all slots, eligible upper, extra mean, floor",
          chunks, degree, *map(float, (error, unweighted, eligible, n*error*eligible, floor)))
    density = (1/arb(LEVEL)-arb("1.25506")/(2*(LEVEL-1)))/two.log()
    assert density > two**-28 and 2*LEVEL < START_BITS
    assert 2*error < arb("3.02e-8")
    print("nonzero pair count above 2^ with probability at least 1 - 2 delta",
          2*(LEVEL-29)-2)
    extra = 8*(chunks+BITS)
    print("random bytes beyond cubic", extra)
    calendar(proofs, n//proofs, START_BITS+128+extra*8//proofs)


def rank(columns):
    basis = {}
    for vector in columns:
        while vector:
            index = vector.bit_length()
            if index not in basis:
                basis[index] = vector
                break
            vector ^= basis[index]
    return len(basis)


def miniature():
    """Every two-bit column assignment on five incidences and every Boolean input."""
    cases = nonzero_top = cancellations = 0
    for columns in product(range(4), repeat=5):
        totals = [0]
        for column in columns:
            totals.extend([x ^ column for x in totals])
        coefficients = [int(x == 0) for x in totals]
        subset_transform(coefficients, -1)
        for mask, actual in enumerate(coefficients):
            selected = [v for i, v in enumerate(columns) if mask >> i & 1]
            r = len(selected)
            dimension = rank(selected)
            # Lifting each column with one extra bit detects an odd dependency.
            odd = rank([v | 4 for v in selected]) > dimension
            predicted = 0 if odd else (-1)**r * 2**(r-dimension)
            assert predicted == actual
            if r > 4:
                assert actual % 8 == 0
            if r > 2:
                assert actual % 2 == 0
            nonzero_top += int(r == 4 and actual % 8 != 0)
            cancellations += int(odd)
            cases += 1
    assert nonzero_top and cancellations
    print("coefficient comparisons, nonzero degree four, odd dependencies",
          cases, nonzero_top, cancellations)


def field_check():
    """Enumerate multilinear evaluations over GF(4) on 1, X, Y, XY."""
    # Basis 1, a with a*a=a+1.
    times = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    checks = worst = 0
    for word in range(1, 16):
        bad = zeros = 0
        for x, y in product(range(4), repeat=2):
            total = 0
            for i, value in enumerate((1, x, y, times[x][y])):
                if word >> i & 1:
                    total ^= value
            zeros += int(total == 0)
            for row in range(4):
                bad += int((row & total).bit_count() % 2 == 0)
                checks += 1
        degree = max(i.bit_count() for i in range(4) if word >> i & 1)
        assert 4*zeros <= 16*degree
        assert bad == 32+2*zeros
        worst = max(worst, bad)
    print("field evaluations with projections, worst accepts per 64", checks, worst)


if __name__ == "__main__":
    with ctx.workprec(192):
        certify()
    miniature()
    field_check()
