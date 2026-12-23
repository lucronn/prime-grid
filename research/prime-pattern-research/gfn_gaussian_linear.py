"""Check a small lifted rational circuit and price the symbolic degree bound."""

from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt

from flint import arb, ctx, fmpz, nmod_mat

from gfn_gaussian_pivots import BUDGETS, HIGH, JOBS, inverse_prices, physical_ceiling, product_prices

P = 97


def fiber():
    """Use all nonzero pairs rather than sampling fourth roots."""
    generic = []
    exceptional = 0
    for x, y in product(range(1, P), repeat=2):
        u, v = x*x % P, pow(y, -2, P)
        g1 = (u-v)*(u+v) % P
        if u == v:
            # After clearing the quotient, g2=u+1 yields both targets 1.
            g2 = (u+1) % P
            assert g1 == (u-v)*g2 and (g2-v)**2 % P == (g2-u)**2 % P == 1
            exceptional += 1
            continue
        g2 = g1*pow(u-v, -1, P) % P
        g3, g4 = (g2-v)**2 % P, (g2-u)**2 % P
        assert (g3, g4) == (pow(x, 4, P), pow(y, -4, P))
        if (g3, g4) == (1, 16):
            generic.append((x, y, pow(x, -1, P), pow(y, -1, P), g1, g2, g3, g4))
    assert len(generic) == 16 and exceptional == 2*(P-1)
    print("Generic points and exceptional input pairs", len(generic), exceptional)
    return generic


def check_lift(row, shifts, roots):
    x, y, a, b = row[:4]
    g1, g2, g3, g4 = [(r*r+c) % P for r, c in zip(roots, shifts, strict=True)]
    u, v = x*x % P, b*b % P
    equations = (x*a-1, y*b-1, g1-u*u+v*v, g2*(u-v)-g1,
                 g3-(g2-v)**2, g4-(g2-u)**2, g3-1, g4-16)
    assert all(value % P == 0 for value in equations)
    h, j, k, l = [2*r for r in roots]
    jacobian = [
        [a, 0, x, 0, 0, 0, 0, 0],
        [0, b, 0, y, 0, 0, 0, 0],
        [-4*x*u, 0, 0, 4*b*v, h, 0, 0, 0],
        [2*x*g2, 0, 0, -2*b*g2, -h, j*(u-v), 0, 0],
        [0, 0, 0, 4*b*(g2-v), 0, -2*j*(g2-v), k, 0],
        [4*x*(g2-u), 0, 0, 0, 0, -2*j*(g2-u), 0, l],
        [0, 0, 0, 0, 0, 0, k, 0],
        [0, 0, 0, 0, 0, 0, 0, l],
    ]
    return nmod_mat([[n % P for n in line] for line in jacobian], P).rank()


def lifted(generic):
    squares = defaultdict(list)
    for i in range(P):
        squares[i*i % P].append(i)
    shifts = []
    for column in zip(*(row[4:] for row in generic), strict=True):
        shift = next(c for c in range(P) if all(len(squares[(g-c) % P]) == 2 for g in column))
        shifts.append(shift)
    totals = []
    for chosen, good in ((shifts, True), (shifts[:2]+[1, shifts[3]], False)):
        count = 0
        for row in generic:
            choices = [squares[(g-c) % P] for g, c in zip(row[4:], chosen, strict=True)]
            for roots in product(*choices):
                rank = check_lift(row, chosen, roots)
                assert (rank == 8) == good
                count += 1
        totals.append(count)
    assert totals == [16*2**4, 16*2**3]
    print("Shifts, full-rank lifts, singular controls", shifts, *totals)


def input_blocks():
    # One fully projected pair, one split prime with a missing conjugate,
    # one inert prime and one omitted coordinate for unused factors.
    hexagon = [(16, 0), (16, 16), (0, 16), (-16, 0), (-16, -16), (0, -16)]
    area2 = sum(x*v-y*u for (x, y), (u, v) in zip(hexagon, hexagon[1:]+hexagon[:1], strict=True))
    assert area2 == 1536 and 2*area2 == 3*32**2
    checks = 0
    for raw in combinations_with_replacement(range(6), 2):
        x, y, z, hidden, w = (raw.count(i) for i in range(5))
        for a, b, c, d in ((x, y, z, w), (x+y, x+y, z+hidden, 2*w)):
            for power in range(-8, 9):
                gauge = 2*max(abs(a), abs(b), abs(a-b))+2*abs(c)+abs(d)
                assert abs(power)*gauge <= 32
                checks += 1
    print("Hexagon area times two, input checks", area2, checks)


def inert_count():
    limit = isqrt(HIGH)
    prime = bytearray([1])*(limit+1)
    for i in range(2, isqrt(limit)+1):
        if prime[i]:
            for j in range(i*i, limit+1, i):
                prime[j] = 0
    norms = [p*p for p in range(23, limit+1, 4) if prime[p]]
    assert norms == [p*p for p in range(3, limit+1, 4) if p*p > 449 and fmpz(p).is_prime()]
    print("Maximum inert count, first and last norm", len(norms), norms[0], norms[-1])
    return len(norms)


def polytope_cost(d, inert):
    i = min(d, inert)
    pairs = (d-i)//2
    # Exact ceiling of 17d-i-pairs*log2(3/2).
    result = 17*d-i+pairs-(3**pairs).bit_length()+1
    assert 16*d <= result <= 17*d
    with ctx.workprec(128):
        bound = 17*d-i-pairs*(arb(3)/2).log()/arb(2).log()
        assert int(bound.ceil().unique_fmpz()) == result
    return result


def original_starts(ceiling):
    input_blocks()
    inert = inert_count()
    for budget in BUDGETS:
        lo, hi = budget//17, budget//16+1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if polytope_cost(mid, inert) > budget:
                hi = mid
            else:
                lo = mid
        assert polytope_cost(lo, inert) <= budget < polytope_cost(hi, inert)
        print("Original starts, budget, pivots, cap, minimum survival %", budget, lo,
              ceiling(lo), round(100*JOBS/ceiling(lo), 6))
    for survival, d in ((50, 1776), (45, 2494)):
        assert survival*ceiling(d-1) < 100*JOBS <= survival*ceiling(d)
        product_prices(polytope_cost(d, inert))


def main():
    lifted(fiber())
    ceiling = physical_ceiling()
    for budget in BUDGETS:
        d = budget//16
        raw = ceiling(d)
        print("Products, pivots, cap, minimum survival %", budget, d, raw, round(100*JOBS/raw, 6))
    inverse_prices(ceiling, step_counts=(16,), survival_rates=(50, 45))
    original_starts(ceiling)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable fiber checks")
    main()
