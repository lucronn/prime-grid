"""Upper limits for candidate-dependent suppression restricted to smaller factors."""

from functools import cache
from math import comb

from flint import arb, ctx

from gfn_size_conditioning import HEIGHTS


@cache
def coefficients(degree):
    return [tuple(comb(n, j) for j in range(1, n+1)) for n in range(1, degree+1)]


def moments(b, v, degree):
    """Raw moments for jump density 1/x on [b,v] in units of the target height."""
    powers = [v**j-b**j for j in range(1, degree+1)]
    raw = [arb(1)]
    for n, factors in enumerate(coefficients(degree), 1):
        raw.append(sum(raw[n-j]*factor*powers[j-1] for j, factor in enumerate(factors, 1))/n)
    return raw


def inverse_bounds(bits, onset, degree):
    """Bracket inverse singleton probability if every increment in [onset,H/2] is absent."""
    height = HEIGHTS[0]
    low, high = bits/height, onset/height
    assert 0 < low < high < arb(1)/2
    raw = moments(low, high, degree)
    series = sum(raw[:-1])
    scale = onset/bits
    lower = series-((1 << (degree+1))-2)*raw[-1]
    upper = series+raw[-1]*(2+(1-high)**(-degree))
    return scale*lower, scale*upper


def endpoints(bits, jobs, independent):
    """Locate one point on each side. Monotonicity concerns the true inverse."""
    threshold = 1/(1-(-arb(2).log()/jobs).exp()) if independent else arb(2*jobs)
    # Approximate the onset with fast real moments, then verify both sides in balls.
    width = HEIGHTS[0]
    estimate = float(threshold*bits)
    for _ in range(10):
        raw = moments(float(bits)/width, estimate/width, 17)
        estimate = float(threshold*bits/sum(raw))
    degree = 6 if jobs < 100 else 23
    scale = 10**6
    middle = round(estimate*scale)
    step = 1
    while True:
        lower = arb(middle-step)/scale
        upper = arb(middle+step)/scale
        if (inverse_bounds(bits, lower, degree)[1] < threshold
                and inverse_bounds(bits, upper, degree)[0] > threshold):
            break
        step *= 2
        assert step < 1000*scale
    print("Bits, jobs, independent, degree, onset bracket", bits.str(13), jobs, independent,
          degree, lower.str(16), upper.str(16))


def controls():
    """Check the polynomial bounds and two inequalities for fragmented support."""
    tests = 0
    for degree in range(1, 15):
        for j in range(201):
            x = arb(j)/100
            truncated = sum(x**k for k in range(degree))
            lower = truncated-((1 << (degree+1))-2)*x**degree
            upper = truncated+2*x**degree
            actual = 1/(1-x) if j < 50 else arb(0)
            assert lower-actual < arb("1e-40") and actual-upper < arb("1e-40")
            tests += 1
    print("Truncation checks", tests)
    for m in range(1, 100):
        x = arb(m)/100
        w = -2*(1-x/2).log()/x
        assert (1-x).exp().sqrt()*w > 2*arb(2).log()
        assert 1/x+1/(1-x).log() > arb(1)/2
    print("Fragmented support controls", 99)


def fragmented_constant():
    """Use both the large-cofactor contribution and the all-small contribution."""
    gamma = arb.const_euler()
    dickman_two = (-gamma).exp()*(3-2*arb(2).log())
    split = arb(".647234977941")
    w = -2*(1-split/2).log()/split
    left = (-gamma+(1-split)/2).exp()*w
    right = dickman_two*w/(2-split)
    floor = arb(".80921007159")
    assert floor < left and floor < right and floor < dickman_two
    assert 1/arb(2).log()-1 < arb(1)/2
    return floor


def sharpened_endpoint(bits):
    """Cross-check the widest moment bracket with truncated Dickman integrals."""
    from gfn_late_tag import dickman

    density = dickman()
    full = moments(arb(0), arb(1), 40)

    def tail(t):
        bounds = [full[j]/t**j for j in range(1, 41)]
        return min(bounds, key=float)

    def inverse(d):
        u = HEIGHTS[0]/d
        boundary = u/2
        cutoff = bits/d
        assert 6 < boundary < 7
        integrals = [arb(0)]*47
        for step in range(6, -1, -1):
            x = boundary-step
            f = density(x)
            prior = integrals
            integrals = []
            for n in range(len(prior)):
                shift = sum(comb(n, j)*prior[j] for j in range(n+1))
                integrals.append((x**(n+1)*f+shift)/(n+1))
        integral = sum(value/u**n for n, value in enumerate(integrals))
        raw = moments(cutoff/u, 1/u, 20)
        derivative = sum((n+1)*value for n, value in enumerate(raw[:-1]))
        lower = derivative-4*2**20*raw[-1]
        upper = derivative+44*raw[-1]
        z = arb(1)/10
        crossing = (2+4*z/u)*(cutoff*tail(boundary-z-1)/(boundary-z)+full[4]*(cutoff/z)**4)
        low = integral-cutoff*upper/u-8*full[2]*(cutoff/u)**2
        high = integral+arb(2)**-46-cutoff*lower/u+crossing+tail(u-1)
        return low/cutoff, high/cutoff

    for d in (arb("25472923.87"), arb("25472923.88")):
        low, high = inverse(d)
        assert low < high
        assert high < 332330 if d < arb("25472923.875") else low > 332330
        print("Sharp onset, inverse less 332330", d.str(14),
              (low-332330).str(12), (high-332330).str(12))


def study():
    constant = fragmented_constant()
    print("Fragment constant", constant.str(17))
    for bits in (arb(44), 83+(arb(5)/4).log()/arb(2).log()):
        for k in (13, 15, 166_165):
            for independent in (False, True):
                endpoints(bits, k, independent)
            available = (arb(HEIGHTS[0])/(2*bits)).log()
            maximum = (2*k/constant).log()
            deficit = available-maximum
            print("Intact, maximum remaining, minimum missing, fraction of log exposure",
                  *(x.str(14) for x in (available, maximum, deficit, deficit/available)))
        for onset in (4096, 65536):
            lower, _ = inverse_bounds(bits, arb(onset), 9)
            print("Onset and 13-job union upper", onset, (13/lower).str(14))
    sharpened_endpoint(83+(arb(5)/4).log()/arb(2).log())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable factor-size controls")
    with ctx.workprec(192):
        controls()
        study()
