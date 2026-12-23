"""Independent certificates for global selection with factorial-moment constraints."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, prod

from flint import arb, arb_mat, ctx

from gfn_count_moments import certificate, weights
from gfn_late_tag import TARGET
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal


def toy_laws():
    """The first zero is marked D. E denotes a further zero, A/B/C counts 1/2/3."""
    examples = (
        ((10, 49, 40, 1), ("DABCE", "DBACE", "ABDCE"),
         (Fraction(3696043, 19013960), Fraction(11109209, 19013960), Fraction(197, 890))),
        ((10, 45, 40, 5), ("DABCE", "DBACE", "DBCAE"),
         (Fraction(8, 63), Fraction(431, 630), Fraction(17, 90))),
    )
    for numerators, priorities, mixture in examples:
        law = [Fraction(n, 100) for n in numerators]
        assert sum(law) == sum(mixture) == 1
        totals = [0, 0]
        hit = cost = 0
        for cells in product(range(4), repeat=3):
            mass = prod(law[x] for x in cells)
            names = ["EABC"[x] for x in cells]
            if "E" in names:
                names[names.index("E")] = "D"
            costs = sorted(int(name in "CE") for name in names)
            cost += mass*sum(costs[:2])
            for order, share in zip(priorities, mixture, strict=True):
                ids = sorted(range(3), key=lambda i: order.index(names[i]))[:2]
                chosen = [cells[i] for i in ids]
                hit += mass*share*(0 in chosen)
                for j in range(2):
                    totals[j] += mass*share*sum(comb(x, j+1) for x in chosen)/2
        for j in range(2):
            assert totals[j] == sum(p*comb(x, j+1) for x, p in enumerate(law))
        occupancy = 1-(1-law[0])**3
        union = 2*(law[0]+law[3])
        assert hit == min(occupancy, union-cost)
        print("Toy occupation, union, expected penalty, hit", occupancy, union, cost, hit)


def verify_cells(depth, nodes):
    """Check common-cell abundance and interpolation margins without rounding counts."""
    mean = (arb(depth)/44).log()
    unit = 1+arb(0, arb("1e-140"))
    w = weights(nodes, [arb(1)]+[mean**j*unit for j in range(1, len(nodes))])
    assert all(x > arb(".0079") for x in w)
    assert HEIGHTS[0] > (100+nodes[-1])*depth
    for x in nodes:
        cell = unit*44/depth*mean**x/factorial(x)
        if x == 0:
            cell -= nominal(HEIGHTS[0], 44)
        assert INVENTORY*cell > 2000
    return w[0]


def windows():
    target = arb(str(TARGET))
    minimum_occupancy = 1-(1-nominal(HEIGHTS[-1], 44)*99/100)**INVENTORY
    maximum_occupancy = 1-(1-nominal(HEIGHTS[0], 44))**INVENTORY
    bad = 7*(48-2000*(1-(-arb(4)).exp())).exp()
    bound = 13*(HEIGHTS[-1]//44)**6*bad
    print("Common-cell interpolation error", bound.str(10))
    assert bound < arb("1e-788")
    for depth, pairs in product((4096, 65536), range(1, 4)):
        nodes = certificate(depth, pairs)[0]
        zero = verify_cells(depth, nodes)
        if 11*zero > maximum_occupancy:
            print("Full iid occupancy", depth, pairs*2)
        else:
            assert 13*zero < minimum_occupancy
            print("Union sharp to remainder", depth, pairs*2, (13*zero).str(13))
    for jobs, last, nodes in (
        (11, 9050, (0, 4, 5, 9, 10)),
        (12, 11980, (0, 4, 5, 9, 10)),
        (13, 19033, (0, 5, 6, 10, 11)),
        (11, 1755, (0, 2, 3, 5, 6, 9, 10)),
        (12, 2006, (0, 2, 3, 5, 6, 9, 10)),
        (13, 2310, (0, 2, 3, 5, 6, 9, 10)),
    ):
        good = jobs*verify_cells(last-1, nodes)
        bad_score = jobs*verify_cells(last, nodes)
        assert minimum_occupancy > good and good-bound > target > bad_score
        print("Order, jobs, first exclusion, left and right", len(nodes)-1,
              jobs, last, good.str(14), bad_score.str(14))


def direct_tail():
    """Use forward differences and a simultaneous solve, independent of interpolation."""
    mean = (arb(65536)/44).log()
    moments = [mean**j for j in range(7)]
    # Relative errors in the full and truncated sums each cost below 1e-140.
    # For the Poisson reference sum positive terms only, up through count 150.
    remainders = []
    for j in range(7):
        probabilities = [mean**v/factorial(v) for v in range(31-j, 151)]
        assert mean/151 < arb("0.05")
        rest = arb(0, probabilities[-1]/19)
        fraction = (sum(probabilities)+rest)*44/65536+arb(0, arb("2e-140"))
        remainders.append(moments[j]*fraction)
    rows = (
        (11, 30, Fraction(28, 479), ".00212141109181296828"),
        (12, 30, Fraction(1, 51), ".00169158129212653459"),
        (13, 27, Fraction(0), ".00139484147788178645"),
    )
    for jobs, rare, tilt, expected in rows:
        nodes = [6, 7, 11, 12, rare]
        if not tilt:
            nodes.append(rare+1)
        values = [(1+tilt*x)*prod(Fraction(u-x, u) for u in nodes) for x in range(7)]
        coeff = []
        while values:
            coeff.append(values[0]/factorial(len(coeff)))
            values = [b-a for a, b in zip(values, values[1:])]
        assert coeff[0] == 1
        tail = [v*INVENTORY/jobs if tilt else arb(0) for v in remainders]
        system, rhs = [], []
        for j, c in enumerate(coeff):
            if not c:
                continue
            derivative = (int(c < 0)-int(c > 0))*moments[j] if j else arb(0)
            system.append([factorial(j)*comb(x, j) for x in nodes]+[derivative])
            rhs.append([moments[j]-tail[j]-(arb(str(TARGET))/jobs if j == 0 else 0)])
        solution = arb_mat(system).solve(arb_mat(rhs))
        eps = solution[len(nodes), 0]
        assert abs(eps-arb(expected)) < arb("6e-21")
        for i, x in enumerate(nodes):
            available = INVENTORY*44*mean**x/(65536*factorial(x)*jobs)
            assert 0 < solution[i, 0] < available*(1-arb("1e-140"))
        for j, c in enumerate(coeff):
            if c:
                continue
            actual = tail[j]+sum(solution[i, 0]*factorial(j)*comb(x, j)
                                 for i, x in enumerate(nodes))
            assert abs(actual/moments[j]-1) < eps
        print("Independent minimum, jobs and epsilon", jobs, eps.str(19))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable global score checks")
    with ctx.workprec(256):
        toy_laws()
        windows()
        direct_tail()
