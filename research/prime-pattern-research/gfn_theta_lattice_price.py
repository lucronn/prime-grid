"""Full-vector replacement and 22-answer bounds for the 2053 by 2970 AP."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import combinations, product
from math import comb, isqrt

from gfn_theta_lattice import L, LIVE, NX, NY, SHIFT
from gfn_theta_rectangle_arms import RISK, TARGET, YEAR, fees


UPPER = D("1.2")
CAP = D(".002")
K = 2**18


def event_bound():
    # Absolute error of any bounded [0,1] statistic on the final label vector.
    z3 = 1/D(2*(K-2)**2)
    z4 = 1/D(3*(K-2)**3)
    cycles = (CAP*UPPER)**2/4
    fourth = UPPER**4/24
    loss = 8*(2*fourth*z4+cycles*z3*K/(K-1))/(1-2*z3)
    print("Power sums", z3, z4)
    print("Fourth mass, cycle mass, event debit", fourth, cycles, loss)
    assert loss < D("2e-16")
    return loss


def check_cycles():
    # A nonzero last shift breaks compatibility of the sole four-cycle.
    cases = 0
    for k in range(2, 8):
        for shift in range(k):
            counts = Counter()
            for a, b, c, d in product(range(k), repeat=4):
                mask = sum(1 << i for i, z in enumerate((a+c, a+d, b+c, b+d+shift))
                           if z % k == 0)
                counts[mask] += 1
            for mask in range(15):
                assert sum(v for word, v in counts.items() if word & mask == mask) == k**(4-mask.bit_count())
            assert counts[15] == (0 if shift else k)
            # Full TV and the fourth-order truncation error, in units 1/k^4.
            absolute = sum(abs(counts[word]-(k-1)**(4-word.bit_count())) for word in range(16))
            assert absolute == 16*abs(counts[15]-1)
            cases += 1
    assert sum((-1)**s*comb(4, s)*(s % 2) for s in range(5)) == -8
    for size in range(1, 12):
        # For a fixed realized strike set use all Boolean functions of its size.
        # The sup error equals half the one-norm of the residual coefficients.
        residual = [int(i == size) for i in range(size+1)]
        for j in range(min(3, size)+1):
            for i in range(j+1):
                residual[i] -= comb(size, j)*comb(j, i)*(-1)**(j-i)
        assert sum(residual) == 0
        assert sum(abs(v) for v in residual) <= 16*comb(size, 4)
    for entries in product(range(3), repeat=6):
        a, b = entries[:3], entries[3:]
        cycles = sum(a[i]*b[i]*a[j]*b[j] for i, j in combinations(range(3), 2))
        assert 4*cycles <= (sum(a)**2+sum(b)**2)**2
    print("Cyclic gates, count functions through size, rectangular weights", cases, 11, 3**6)


def scores(t, debit):
    # Average the conditional Taylor bound over Walsh unions of disjoint blocks.
    assert 2*UPPER/NX < CAP and 4*CAP*UPPER < 1
    spread = CAP*UPPER-UPPER**2/NX
    costs = [D(1)]
    for k in range(1, 2049):
        center = k*t/NX
        at_mean = (-2*center).exp()
        coefficient = (1-(1+2*center)*at_mean)/center**2
        variance = spread*k*(NX-k)/(NX*(NX-1))
        costs.append(at_mean+coefficient*variance)
    cumulative = [D(0)]
    for a, b in zip(costs, costs[1:]):
        cumulative.append(cumulative[-1]+a+b)
    return [1-debit-(cumulative[1024]+cumulative[h+1024]-cumulative[h])/4096
            for h in range(1025)]


def price():
    assert all(NX % p for p in range(2, isqrt(NX)+1))
    loss = event_bound()
    square = D(LIVE)/(2*L*(K-1))
    debit = RISK+square+loss+D(NX*(NX-1))/2**128+D("1e-40")
    print("Square, all losses", square, debit)
    tested = []
    for density in (D(1), D(".99")):
        rate = D("1.781072417990197")*40*density/333192839
        assert 2**21*rate < D(".5") and 2043*rate <= CAP
        t = LIVE*rate
        assert t < UPPER
        values = scores(t, debit)
        chosen = next(h for h in range(1, 1025) if values[h] >= TARGET)
        print("Density, total, 21 upper, h", density, t, 2**21*rate, chosen)
        print("Before, chosen, full", *(str(values[k])[:18] for k in (chosen-1, chosen, 1024)))
        tested.append(values)
    print("Matched h", chosen, *(str(v[chosen])[:18] for v in tested))
    visits = (chosen+1024)*NY-1
    print("Visits, full, change vs former", visits, 2048*NY-1, D(visits)/5379133-1)
    for fee in fees(SHIFT*L-1, 332192822):
        # 30 s dedicated to the new sieve and independent preparations.
        fixed = fee+30
        for factor in (1, 2):
            available = YEAR-factor*fixed
            print("Fixed, available, per answer, per visit", *(round(v, 9) for v in
                  (factor*fixed, available, available/22, available/visits)))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        check_cycles()
        price()
