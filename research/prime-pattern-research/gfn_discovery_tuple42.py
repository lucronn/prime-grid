"""Bound the change in gross discovery odds from post-screen polynomial root overlaps."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

from gfn_discovery_prefix42 import WINDOWS, blocks


X = 1 << 82
MASS = F(71, 100)
HEIGHT = 340_000_000


def tail(n):
    """Upper bound on sum of MASS^j/j! over j >= n."""
    return MASS**n/factorial(n)/(1-MASS/(n+1))


def bounds(degree, order, *, dyadic):
    assert order % 2 == 0 and degree+1 <= 1 << 30
    a = F(degree*order, X)
    # A common root costs at least one q in the Sylvester determinant.
    common = F(2*degree*(HEIGHT+15), 82*X)
    if dyadic:
        assert degree == 1 << 21
        # At most one possible q per interval of width 2D.
        pairs = degree**2*(F(1, X**2)+F(1, 2*degree*X))
    else:
        # Central binomial coefficient on each dyadic interval.
        pairs = F(4*degree**2, 82*X)
    limit = max(common, pairs)/(1-a)**2
    radius_max = comb(order, 2)*limit
    assert radius_max/(1-radius_max) < F(1, 10**7)
    # The inverse on subsets through order m stays nonnegative even
    # with an additive .02 error in each normalized joint moment.
    assert 1-MASS > (F(1, 10**7)+F(1, 50))*tail(0)

    # Sum absolute errors in R_S = 1 + H_S - J_S + error over small subsets.
    error = F(0)
    direct_up = direct_down = F(0)
    for k in range(2, order+1):
        c = comb(k, 2)
        mass = MASS**k/factorial(k)
        radius = c*limit
        error += mass*(c*(common*a/(1-a)+pairs*((1-a)**-2-1)) +
                       radius**2/(2*(1-radius)))
        # Independent check without using signed cancellations.
        gain = c*common/(1-a-c*common)
        loss = c*pairs/(1-a)**2
        direct_down += mass*(loss if k%2 else gain)
        if k < order:
            direct_up += mass*(gain if k%2 else loss)
    # Extend H and J only, not the joint moment hypothesis, beyond the two truncations.
    def omitted(n):
        return max(common, pairs)*MASS**2/2*tail(n-2) + MASS**n/factorial(n)

    up = MASS**2/2*pairs+error+omitted(order)
    down = MASS**2/2*common+error+omitted(order+1)
    direct_up += MASS**order/factorial(order)
    direct_down += MASS**(order+1)/factorial(order+1)
    assert up < direct_up and down < direct_down
    print("D, order, common, pairs, approximation error", degree, order, float(common),
          float(pairs), float(error))
    print("Naive and cancellation intervals", -float(direct_down), float(direct_up),
          -float(down), float(up))
    return up, down


def saving_threshold(n, p, up, down):
    """Deviation from the overlap model needed to fund 1% fewer primary tests."""
    quota = 99*n//100
    gap = (1-p)**quota-(1-p)**n
    # This calculator uses the nominal decimal rate as a rational. Bound
    # the finite geometric difference independently by alternating sums.
    prob = F(p)
    def gross(count, terms):
        return sum((-1)**(j+1)*comb(count, j)*prob**j for j in range(1, terms+1))
    minimum = gross(n, 20)-gross(quota, 19)
    maximum = gross(n, 19)-gross(quota, 20)
    assert minimum < F(gap) < maximum
    mass11 = sum(comb(quota, j)*prob**j for j in range(2, 12))
    mass12 = mass11+comb(quota, 12)*prob**12
    necessary = (minimum-up)/mass11
    sufficient = (maximum+down)/mass12
    assert 0 < necessary <= sufficient < F(1, 50)
    print("Reduced quota, probability gap, necessary and sufficient errors",
          quota, gap, float(necessary), float(sufficient))


def exact_checks():
    # Verify all root memberships and nonuniform marginals on six labels.
    probs = tuple(F(i+1, 32) for i in range(6))
    labels = set(range(len(probs)))
    subsets = [set(s) for k in range(7) for s in combinations(labels, k)]
    weights = [prod(probs[i] for i in s) for s in subsets]
    exact = [w*prod(1-probs[i] for i in labels-s) for s, w in zip(subsets, weights)]
    assert sum(exact) == 1
    for group in subsets:
        left = sum((-1)**len(s)*w*max(0, len(s & group)-1) for s, w in zip(subsets, weights))
        right = sum(w for s, w in zip(subsets, exact) if s <= group and len(s) >= 2)
        assert left == right
        left = sum((-1)**len(s)*w*comb(len(s & group), 2) for s, w in zip(subsets, weights))
        right = sum(w for s, w in zip(subsets, exact) if s <= group and len(s) == 2)
        assert left == right

    # Evaluate the full two-period law directly. Shared roots raise some
    # joint moments even while reducing the chance of any success.
    cases = 0
    for degree, moduli in ((2, (13, 17)), (4, (17, 41))):
        d = prod(moduli)
        for shift in (0, 1, 2, 3):
            bases = [2, 4, 6, 8, 10]
            def hit(b, x, q):
                return pow(b*x+shift, degree, q) == q-1

            counts = [0]*32
            for coords in product(*(range(q) for q in moduli)):
                mask = sum(1 << j for j, b in enumerate(bases)
                           if all(not hit(b, x, q) for x, q in zip(coords, moduli)))
                counts[mask] += 1
            union = F(0)
            for mask in range(1, 32):
                live = [b for j, b in enumerate(bases) if mask >> j & 1]
                direct = F(sum(c for m, c in enumerate(counts) if m & mask == mask), d)
                predicted = prod(F(q-degree, q)**len(live) for q in moduli)
                for q in moduli:
                    roots = [{x for x in range(q) if hit(b, x, q)} for b in live]
                    assert all(len(r) == degree for r in roots)
                    predicted *= F(q-len(set.union(*roots)), q)/F(q-degree, q)**len(live)
                assert predicted == direct
                union += (-1)**(len(live)+1)*predicted
                cases += 1
            assert union == 1-F(counts[0], d)
    print("Subset identities, direct tuple checks", 2*len(subsets), cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact controls")
    exact_checks()
    with localcontext() as ctx:
        ctx.prec = 55
        p = blocks.depth.GRID.PROBABILITY*blocks.depth.depth(WINDOWS)
        n = 1_591_069
        assert WINDOWS << 44 >= X and p*n < Decimal(".71")
        step = p*(1-p)**n
        print("Nominal mean, gross probability, one more primary", p*n, 1-(1-p)**n, step)
        for degree, order, dyadic in ((HEIGHT, 12, False), (1 << 21, 12, True), (1 << 21, 20, True)):
            up, down = bounds(degree, order, dyadic=dyadic)
            print("Upper gain in equivalent primaries", float(up/F(step)))
            if dyadic and order == 12:
                saving_threshold(n, p, up, down)
