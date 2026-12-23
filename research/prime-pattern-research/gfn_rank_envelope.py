"""Test persistent heterogeneous ranking against the measured 40–44 bit inventory."""

from fractions import Fraction
from itertools import product

from flint import arb, ctx

import gfn_conditioned_signs as signs
import gfn_size_conditioning as size
from structure import progression_primes


COUNT = signs.POPULATION
PRICE = Fraction("112353.622916978")
JOB = (size.HEIGHTS[0]-374)*size.PRIMARY_MS/size.YEAR_MS
SAMPLE = (2_582_841_567_028_689, 271_453_962_162_849_093_383_741_083,
          102_970_167_688, 107_423_392_071)


def sign_bounds(h):
    """Bound three population moments using the recorded iid sample."""
    n, scale = signs.ROWS, signs.SCALE
    total, squares, low, high = SAMPLE
    mean = arb(total)/(n*scale)
    d = h-mean
    v = h*h-2*h*mean+arb(squares)/(n*scale**2)
    assert max(abs(h-arb(j)/scale) for j in (low, high)) < arb(".01")
    # Globally 0 <= x_i <= sum 1/k <= 2h.
    positive = (v.sqrt()+d)/2
    limits = arb(".000080"), arb(".00032"), arb(".000008")
    for upper, observed, second, maximum, stake in zip(
            limits, (d, positive, v), (v, v, v/10_000), (h, h, h*h), (10, 10, 100), strict=True):
        assert stake*(maximum-upper) < 1
        # Negative log argument is bounded by .1 on the observed sample.
        assert (arb(".01") if stake == 10 else arb(".0001"))*stake <= arb(1)/10+arb("1e-40")
        dispersion = second+upper**2  # All three empirical means are nonnegative.
        assert observed > 0
        log_bet = n*(stake*(upper-observed)-stake**2*dispersion/arb("1.8"))
        print("Observed upper, limit, log bet", *(x.str(15) for x in (observed, upper, log_bet)))
        assert log_bet > arb(10**7).log()
    return limits


def point_checks(h, length, delta, cap):
    """Verify the pointwise tangent from raw test values across both sides of t."""
    tested = 0
    for i, j, k in product(range(16), range(1, 16), range(-10, 11)):
        a, t, error = arb(i)/10, arb(j)/10, h*k/10
        c = (-h*cap).exp()*delta*(length-h)**2/(2+(length-h)*(cap-t))
        base = (-h*t).exp()
        tangent = base*(1+delta*((-length*(a-t)).exp()-1))
        bound = tangent+t*base*error+(cap**2/2+1/(4*c))*error**2
        residual = bound-(-a*(h-error)).exp()
        if i == j and k == 0:
            assert residual.contains(0)
        else:
            assert residual > 0, (i, j, k, residual)
        tested += 1
    print("Pointwise tangent tests", tested)


def bracket(test, lo, hi, grid):
    """Find two neighboring grid points on opposite sides of the rejection gate."""
    assert not test(arb(lo)/grid) and test(arb(hi)/grid)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if test(arb(mid)/grid):
            hi = mid
        else:
            lo = mid
    return arb(hi)/grid


def study():
    positions = [q >> 24 for q in progression_primes(1 << 24, 1 << 44) if q > 1 << 40]
    assert (len(positions), positions[0], positions[-1]) == (66_689, 65_548, 1_048_560)
    h, _ = signs.local_moments(positions)
    off = signs.covariance(positions)
    signed, positive, square = sign_bounds(h)
    level, debit, cap = arb(".05"), arb("3e-7"), arb("1.5")
    p = arb.const_euler().exp()*40/size.HEIGHTS[0]
    length = -p.log()
    delta = h/length
    b = 83+(arb(5)/4).log()/arb(2).log()
    theta = -(p*b/40).log()/length
    mu = COUNT*p
    step = COUNT*cap/positions[0]
    assert 0 < delta < theta < 1 and cap*h < 1
    print("h, p, theta, total proxy mass", *(x.str(16) for x in (h, p, theta, mu)))
    point_checks(h, length, delta, cap)

    def required(k):
        return (arb(1)/(2*k**(1-theta)))**(1/theta)/mu

    def tail(k, alpha, budget=1, coarse=False):
        f = arb(k)/COUNT
        rest = budget+p.sqrt()-alpha
        t0 = -(p*alpha/f).log()/length
        t1 = -(p*rest/(1-f)).log()/length
        assert 0 < t0 < t1 < cap
        left, right = (-h*t0).exp(), (-h*t1).exp()
        center = f*left+(1-f)*right
        c = (-cap*h).exp()*delta*(length-h)**2/(2+(length-h)*(cap-t0))
        r0, r1 = t0*left, t1*right
        correction = r0*signed+(r1-r0)*positive+(cap**2/2+1/(4*c))*square
        if coarse:
            correction = cap*positive
        upper = center+correction
        gap = size.INVENTORY-COUNT*upper
        if gap <= 0:
            return arb(1), upper
        assert gap > 0
        variance = COUNT*((1-upper**2)/2+off)
        return (-gap**2/(2*(variance+step*gap/3))).exp()+debit, upper

    annual = 1//JOB
    tenth = PRICE//(10*JOB)
    assert (annual, tenth) == (15, 169_068)
    for k in (annual, tenth):
        need = required(k)
        risk, upper = tail(k, need)
        alpha = bracket(lambda a: tail(k, a)[0] < level, 10**9, 6*10**9, 10**10)
        union = k**(1-theta)*(alpha*mu)**theta
        limit = bracket(lambda u: tail(k, need, u)[0] >= level, 10**9, 15*10**8, 10**9)
        assert risk < level and union < arb(".5")
        print("k, required fraction, capped survival, tail, fraction upper, union, budget threshold",
              k, *(x.str(15) for x in (need, upper, risk, alpha, union, limit)))
        # Construct a mean-matching alternative when the total proxy constraint is removed.
        top = (1-(-arb(2).log()/k).exp()).log()/(p*b/40).log()
        share = arb(2*k)/COUNT
        assert 0 < top < cap
        assert 1-share+share*(-top*(2*h+arb(".000000563"))).exp() > arb(size.INVENTORY)/COUNT
        assert share+(1-share)*(-cap*h).exp()+cap*positive < arb(size.INVENTORY)/COUNT
        print("Intensity on a favored group of 2k", top.str(15))

    for coarse in (True, False):
        lo, hi = tenth, 600_000
        while hi-lo > 1:
            mid = (lo+hi)//2
            if tail(mid, required(mid), coarse=coarse)[0] < level:
                lo = mid
            else:
                hi = mid
        lower = tail(lo, required(lo), coarse=coarse)[0]
        upper = tail(hi, required(hi), coarse=coarse)[0]
        assert lower < level <= upper
        print("Coarse, last rejected, adjacent tails, years and maximum speedup",
              coarse, lo, lower.str(14), upper.str(14), float(hi*JOB), float(PRICE/(hi*JOB)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exposure and concentration checks")
    with ctx.workprec(192):
        study()
