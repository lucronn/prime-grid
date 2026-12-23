"""Audit the conditional information limit for first divisors around many related bases."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial

from flint import arb, ctx

from prime_thirteen_survival_bound import RANKS
from prime_thirteen_survival_joint import incidence


L = 1 << 21
K = 1 << 20
J = 1 << 58
D = 30_030
CORES = 868_875
HALVES = 5_801_814
ACTIVE = 1_644_729


def toy_column(q):
    """Four three-wise independent coordinates, with the fourth determined by the first three."""
    k = (q-1)//4
    values = [x for x in range(1, q) if pow(x, (q-1)//2, q) == (-1)**k % q]
    assert len(values) == 2*k
    root = next(x for x in values if x*x % q == q-1)
    other = next(x for x in values if x*x % q != q-1)
    column = Counter()
    for x, y, z in product(values, repeat=3):
        w = y*z*pow(x, -1, q) % q
        # A triple foreign hit forces x = -root, the unobserved central root.
        flags = (x == root, x == other, y == root, z == root, w == q-root)
        mask = sum(int(flag) << i for i, flag in enumerate(flags))
        column[mask, x*x % q != q-1] += 1
    return column


def toy():
    # Always reveal the first hit of each of five sites. The two low bits
    # belong to the target group. Compare full transcript probabilities.
    laws = {(0, ()): (Fraction(1),)*3}
    upper = 0
    for q in (29, 37, 41):
        k = (q-1)//4
        column = toy_column(q)
        total = column.total()
        safe = sum(n for (_, good), n in column.items() if good)
        assert Fraction(total-safe, total) == Fraction(1, k)
        updated = {}
        upper += Fraction(2*3**2, k*(2*k)**2)
        for (seen, record), weights in laws.items():
            all_masks, live_masks = Counter(), Counter()
            own, live_own = Counter(), Counter()
            for (mask, good), n in column.items():
                fresh = mask & ~seen
                all_masks[fresh] += n
                live_masks[fresh] += n*good
                own[fresh & 3] += n
                live_own[fresh & 3] += n*good
            diff = 0
            for mask, n in all_masks.items():
                raw = Fraction(n, total)
                live = Fraction(live_masks[mask], safe)
                synthetic = Fraction(live_own[mask & 3]*n, safe*own[mask & 3])
                diff += abs(live-synthetic)
                if mask & 3:
                    assert synthetic <= raw*Fraction(k, k-1)
                else:
                    assert synthetic <= raw*(1 + Fraction(k, 2*(k-1)**2))
                updated[seen | mask, record+(mask,)] = (
                    weights[0]*raw, weights[1]*live, weights[2]*synthetic)
            assert diff/2 <= Fraction(2*3**2, k*(2*k)**2)
        laws = updated
    assert all(sum(w[j] for w in laws.values()) == 1 for j in range(3))
    error = sum(abs(live-synthetic) for _, live, synthetic in laws.values())/2
    raw_gap = sum(abs(raw-live) for raw, live, _ in laws.values())/2
    assert 0 < error <= upper and error < raw_gap
    print("Transcripts, raw variation, synthetic variation, bound", len(laws), raw_gap, error, upper)


def price(weight, *, square):
    if square:
        # At most seven odd sites per row. The middle is already composite.
        m, sites, cap = 62*90, 90*(CORES+HALVES), 180
        assert 638*(6*D+6) < 1 << 27
        count = m*(L*27//42)
        threshold = 4
    else:
        m, sites, cap = 19*12, 12*(CORES+ACTIVE), 24
        count = 19*2*sum(L*(638*r*D).bit_length()//42 for r in range(1, 7))
        threshold = 2
    assert sites <= cap*RANKS
    h = K//40
    theta = 4/arb(h).log()
    third = theta*(1+arb(2*h)/K)/(2*(K-1)**2)
    tv = 4*cap**2*weight*third/L**2
    assert tv < 2*sites**2*third/L**2
    # At real t, the number of positions K..floor(t) is at most t-K+1.
    width = h+1
    endpoint = K-width+count/(m*theta)
    assert endpoint > K
    mass = m*theta*((endpoint/K).log()+arb(width)/K)
    assert mass < arb(count)/K
    eta = mass/(L*(1-arb(1)/K)*(1-arb(m)/(L*K)))
    rate = arb(m)/L*(4/arb(J).log()+4*(arb(J).log()/arb(K).log()).log())
    b = arb(1)/(K-1)
    leading = (b*threshold).exp()
    first = RANKS*b.expm1()*leading*rate**(threshold+1)/factorial(threshold+1)
    ratio = b.exp()*rate/(threshold+2)
    assert ratio < 1
    moment = leading + first/(1-ratio)
    multiplier = eta.exp()*moment
    p = arb("1.781072417990198")*42/333_192_839
    print("Square, m, sites, collision count", square, m, sites, count)
    print("eta, lambda, max moment, multiplier, TV",
          *(v.str(12) for v in (eta, rate, moment, multiplier, tv)))
    for tests in (1, 14, 1_582_313):
        units = tests*multiplier+RANKS*tv
        print("Jobs, ratio to union, upper probability", tests, (units/tests).str(12), (p*units).str(12))
    needed = (arb(1)/(2*p)-RANKS*tv)/multiplier
    print("Necessary tests for 50%", needed.ceil().unique_fmpz())
    assert needed > 2_200_000
    assert multiplier+RANKS*tv/14 < arb("1.003" if square else "1.00008")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the exact and numerical checks")
    toy()
    with ctx.workprec(224):
        weight = incidence()
        for square in (False, True):
            price(weight, square=square)
