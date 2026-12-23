"""Compare public slates after cancelling their actual overlap on the shift-four grid."""

from itertools import combinations, product
from math import exp, expm1, log1p, prod

from flint import arb, ctx

from gfn_discovery_rank_probe import BUDGETS, HIGH, LOW, SIGMA


H, J, K = ".101087296434", ".008053088075", ".00932001100056"
COUNT, GRID = 3_600_000, 5_760_000
DELTA = "1e-8"


def two_signs():
    """Use the same Gram bound on either orientation of every row."""
    m, rows = 71719, 65536
    eta, stake = arb(".98"), arb(".15")
    risk = arb(10**9).log()
    q = arb(2352463704)/(32768*m*m)
    moment = (q.sqrt()+(-(1-eta).log()-eta)*q/eta+risk/(32768*eta))/4
    ceiling = arb(".001105762389966018")
    assert moment < ceiling
    gamma = m*stake/rows
    phi = -4*((1-stake/2).log()+stake/2)
    bounds = []
    for d in (7064441, 6957103):
        cost = -(1-gamma/2).log()*d/m+m*phi*ceiling
        excess = (cost+risk)/(m*stake)
        units = int(float(excess)*10**6)+1
        assert units-1 < 10**6*excess < units
        bounds.append(arb(units)/10**6)
        print("Sign sum, upper, rounded ppm", d, excess.str(14), units)
    return bounds


def errors(upper):
    """Bound the absolute error on any public all-misses list of size up to Q."""
    n = 1_578_221
    delta = arb(256)*n/((13 << 56)-n-1)
    mass = n*upper
    error = (mass*delta.exp()).exp()-mass.exp()
    assert error < arb(DELTA)
    return error


def first_open(q, witness):
    """A positive value excludes the count. Check both neighboring integers."""
    lo, hi = 0, q
    assert witness(lo) > 0 and witness(hi) < 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        value = witness(mid)
        if value > 0:
            lo = mid
        else:
            assert value < 0
            hi = mid
    assert witness(lo) > 0 > witness(hi)
    return hi


def prices():
    minus, plus = two_signs()
    h, j, k = map(arb, (H, J, K))
    rounding = arb(1)/(2*((1 << 55)-1))
    tails = arb(46922)/2**59+arb(70383)/(5*2**57)
    assert rounding < arb("1e-14") and tails+rounding < arb("1e-12")
    loss = (h*COUNT*minus+j*GRID*arb(".002046745514357")+
            k*GRID*arb(".00208715416429"))
    extra = 2*((h/2).exp()-1)*COUNT*plus
    print("First-order row loss, convex upper excess", loss.str(14), extra.str(14))
    for q, _ in BUDGETS:
        density = arb(1) if q == 1_562_424 else arb(".99")
        scale = arb("1.781072417990198")*79*density
        low, high = scale/333192839, scale/332192807
        upper = high*(h+j+k+arb("1e-14")).exp()
        miss = (1-upper)**q
        tail = arb(SIGMA**2)/(LOW-q)**2
        print("Q, density, slate error", q, density, errors(upper).str(14))
        for signs in (False, True):
            gain = extra if signs else arb(0)
            cost = loss if signs else arb(0)
            exponent = (h/2 if signs else h)+j+k+arb("1e-14")
            rate = high*exponent.exp()/(1-upper)

            def below_half(t):
                return (-rate*(t+gain)).exp()-arb(".5")-arb(DELTA)

            absolute = first_open(q, below_half)
            work = arb(absolute)*332192433*arb(".00648008869930816857")/31557600
            print("Signs, absolute first open, minimum primary years, upper chance at 90% quota and 14",
                  signs, absolute, work.str(12),
                  (arb(".5")-below_half(9*q//10)).str(12), (14*upper).str(12))
            for ordered in (False, True):
                width = arb(1) if ordered else high/low
                premium = (j+k)/2+arb("1e-12") if signs else h+j+k+arb("1e-14")
                ratio = width*premium.exp()/(1-upper)
                # A comparison including the width trims gives away the
                # first four expected missing slots to the rival.
                def gap(t):
                    advantage = q-t-cost-ratio*gain-(ratio-1)*(HIGH-q)
                    return ((1-tail)*miss*low*advantage-upper*(ratio-1)*SIGMA/2
                            -4*upper-2*arb(DELTA))

                first = first_open(q, gap)
                if signs:
                    assert absolute > 1_500_000 and gap(995*q//1000) > 0
                print("Ordered, ratio, first open, jobs and % saved, gap on each side, 10% cut",
                      ordered, ratio.str(12), first, q-first, round(100*(q-first)/q, 6),
                      *(gap(t).str(11) for t in (first-1, first, 9*q//10)))


def controls():
    """Enumerate subsets and signed exposures. Use true height on ordered entries."""
    n, q, t = 5, 3, 2
    signed = (-.5, 0, .5)
    slopes = [.13-i*.006 for i in range(n)]
    h, j = .12, .05
    cap = slopes[0]*exp(h+j)
    pairs = []
    for a in combinations(range(n), q):
        for b in combinations(range(n), t):
            left, right = set(a)-set(b), set(b)-set(a)
            ordered = max(left) < min(right, default=n)
            sep = slopes[max(left)] if ordered else slopes[-1]
            factor = 1 if ordered else slopes[0]/slopes[-1]
            pairs.append((a, b, left, right, sep, factor))
    trials = disjoint = duplicate_charge = 0
    for signs in product(signed, repeat=n):
        late = [j if d > 0 else 0 for d in signs]
        probabilities = [p*exp(h*(.5+d)+v) for p, d, v in zip(slopes, signs, late, strict=True)]
        logs = [-log1p(-p) for p in probabilities]
        for a, b, left, right, sep, factor in pairs:
            diff = sum(logs[i] for i in a)-sum(logs[i] for i in b)
            remaining = sum(logs[i] for i in left)-sum(logs[i] for i in right)
            assert abs(diff-remaining) < 1e-14
            ratio = factor*exp(j/2)/(1-cap)
            deficit = sum(-h*min(0, signs[i])+j/2 for i in left)
            surplus = 2*expm1(h/2)*sum(max(0, signs[i]) for i in right)
            bound = sep*exp((h+j)/2)*(len(left)-deficit-ratio*(len(right)+surplus))
            assert bound <= diff+1e-14
            hit_gap = prod(1-probabilities[i] for i in b)-prod(1-probabilities[i] for i in a)
            assert hit_gap >= min(1, (1-cap)**q)*max(diff, 0)+min(diff, 0)-1e-14
            duplicate_charge += diff > 0 and sum(logs[i] for i in left) < sum(logs[i] for i in b)
            trials += 1
            disjoint += len(left) == q
    assert duplicate_charge and disjoint
    print("Tiny slates, disjoint, failures charging common rows to one side",
          trials, disjoint, duplicate_charge)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact interval checks")
    controls()
    with ctx.workprec(160):
        prices()
