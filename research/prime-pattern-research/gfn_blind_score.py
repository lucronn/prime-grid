"""Sharp iid score visibility with uniform single locations and dependent increments."""

from fractions import Fraction
from itertools import product

from flint import arb, ctx

from gfn_late_tag import TARGET, hit
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal
from gfn_thin_test import JOBS, poisson


def endpoint(prime):
    target = arb(str(TARGET))
    scale = 10**18
    lo, hi = 550*scale, 700*scale

    def difference(tick):
        return hit(INVENTORY, JOBS, prime, prime*tick/(44*scale))-target

    assert difference(lo) > 0 > difference(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if difference(mid) > 0:
            lo = mid
        else:
            hi = mid
    assert difference(lo) > 0 > difference(hi)
    depth = arb(lo+hi, 1)/(2*scale)
    last = lo//scale
    assert last < depth < last+1
    left, right = (difference(i*scale) for i in (last, last+1))
    assert left > 0 > right
    print("Endpoint, last depth, adjacent margins", depth.str(16), last,
          left.str(7), right.str(7))
    return depth


def construction(prime, b):
    """Preserve the complete Y law and each X-conditional single-location marginal."""
    mean = (arb(65536)/44).log()
    mu = (b/44).log()
    p = mu/mean
    unseen = mean-mu
    purity = 44/b
    frequency = prime/purity
    assert 2 < 7*p < 3 and p < arb(".5")
    q = [poisson(mu, j) for j in range(80)]
    assert q[0].overlaps(purity)

    # For every j >= 9 the two nonzero likelihood ratios are bounded at j=9.
    diagonal = unseen.exp()
    support_one = diagonal*(1-p)/(9*p-1)*(mu/unseen)**8
    assert frequency*max(diagonal, support_one) < arb(".001")
    companion = [j*(1-p)/(j*p-1) for j in range(9, 81)]
    assert 0 < companion[-1] < companion[0]
    # Bound both omitted sums by the first moment on the omitted Poisson tail.
    tail = mu*poisson(mu, 79)/(1-mu/80)
    error = arb(0, (1+companion[-1])*tail)
    assert error.abs_upper() < arb("1e-75")
    y1 = q[1]-sum(q[j]*companion[j-9] for j in range(9, 80))+error
    extra = sum((j-8)*q[j]*(1+companion[j-9]) for j in range(9, 80))+error
    mass7 = 8*(1-purity)-mean+extra
    assert mass7 > 0
    split = {2: (3-7*p)*mass7, 3: (7*p-2)*mass7}
    rem = {j: q[j]-split.get(j, 0) for j in range(2, 9)}
    rem[1] = y1

    ratios = [frequency*max(diagonal, support_one), frequency*purity/poisson(mean, 0)]
    for x, row in ((7, split), (8, rem)):
        assert min(row.values()) > 0
        assert sum((j-x*p)*v for j, v in row.items()).contains(0)
        for j, mass in row.items():
            baseline = q[j]*poisson(unseen, x-j)
            ratios.append(frequency*mass/baseline)
    assert all(0 < r < arb(".000351376") for r in ratios)
    print("Purity, X=7, X=8, Y=1 remainder, max tag cap", purity.str(13),
          mass7.str(11), sum(rem.values()).str(11), y1.str(11), max(map(float, ratios)))


def small_controls():
    """Enumerate all quarter-step posteriors over four ordered bins at fixed mass."""
    n, k = 5, 2
    laws = [row for row in product(range(3), repeat=4) if sum(row) == 3]
    opt = (2, 1, 0, 0)
    values = dict.fromkeys(laws, 0)
    for ranks in product(range(4), repeat=n):
        i, j = sorted(ranks)[:k]
        for row in laws:
            values[row] += 16-(4-row[i])*(4-row[j])
    assert all(values[row] < values[opt] for row in laws if row != opt)
    print("Ordered-bin control", len(laws), "laws, maximum", Fraction(values[opt], 16*4**n))


def study():
    for height, density in product(HEIGHTS, (arb(1), arb(".99"))):
        prime = density*nominal(height, 44)
        print("Height, density", height, float(density))
        construction(prime, endpoint(prime))
        if height == HEIGHTS[0] and density > arb(".995"):
            construction(prime, 44/arb(".074"))


if __name__ == "__main__":
    ctx.prec = 300
    small_controls()
    study()
