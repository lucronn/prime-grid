"""Selection by one no-hit bit with a longer, smooth analytical denominator sum."""

from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd, lcm, prod

from flint import acb, arb, ctx

from prime_norm_window_sampler import calendar
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_log import first_feasible, net, wheel_density

TERMS = 96


@cache
def coefficients():
    """Power series for J2 and J3 in their respective transformed variables."""
    odd = prefix = discounted = arb(0)
    second, third = [], []
    for degree in range(1, TERMS+1):
        if degree % 2:
            odd += arb(1)/degree
        coeff = 2*odd/(degree+1)
        second.append(coeff)
        prefix += coeff
        discounted = (discounted+coeff)/3
        third.append((prefix-discounted)/(degree+2))
    return second, third


def polynomial(y, series, start):
    assert 0 <= y and y <= arb('.50001')
    value = arb(0)
    for c in reversed(series):
        value = c+y*value
    # Every coefficient is at most two. Include both series remainders in Arb.
    tail = 2*y**(TERMS+start)/(1-y)
    assert tail < arb(2)**-94
    return y**start*value+arb(0, tail)


def integrals(r):
    """Return (I_j, J_j), including 1/j! in both simplex integrals."""
    first = r.log()
    single = (r*first-r+1, first)
    zero = (arb(0), arb(0))
    if r <= 2:
        return single, zero, zero
    c2, c3 = coefficients()
    second = polynomial((r-2)/r, c2, 2)
    double = (r*second-((r-1)*(r-1).log()-r+2), second)
    if r <= 3:
        return single, double, zero
    y = (r-3)/(r-1)
    third = polynomial(y, c3, 3)
    shifted = (r-1)*polynomial(y, c2, 2)-((r-2)*(r-2).log()-r+3)
    return single, double, (r*third-shifted, third)


def error_check():
    """Uniform analytical debit for L/4 <= level <= L."""
    two = arb(2)
    b = LEVEL_BITS*two.log()
    a = b/4
    delta = 2/a**2
    assert arb(4).log()+delta < 2
    assert (1+2*b)*two**(2*LEVEL_BITS-START_BITS+26+24) < two**-122
    # Ordered convolution errors before division by j!, summed through order three.
    harmonic = (1/a+2*delta)*arb(8)/3
    replacement = 5*(b+1)*delta
    repeated = 2*(b+1)*two**(-LEVEL_BITS//4)
    assert harmonic+replacement+repeated < arb('.00001')
    print('harmonic, product replacement, repeated below 2^-100',
          float(harmonic), float(replacement), repeated < two**-100)
    # Positivity at the integer endpoints proves positivity throughout by the
    # decreasing delay recurrence r*J'(r) = -J(r-1) on consecutive intervals.
    for endpoint in (2, 3, 4):
        one, two_terms, three = integrals(arb(endpoint))
        density = 1-one[1]+two_terms[1]-three[1]
        assert density > 0
        print('endpoint and smooth derivative', endpoint, float(density))


def effective(level, order=3):
    """Equivalent base-two level for the common occupancy bound."""
    assert 4*level >= LEVEL_BITS and level <= LEVEL_BITS
    assert order in (1, 3)
    log2 = arb(2).log()
    gamma = arb.const_euler()
    mass = LEVEL_BITS*log2+gamma
    for j, (i_term, j_term) in enumerate(integrals(arb(LEVEL_BITS)/level)[:order], 1):
        mass += (-1)**j*(level*log2*i_term+gamma*j_term)
    return (mass-arb('.00001'))/log2


def independently_integrated(level):
    """Check both series by integrating the simplex section with a dilogarithm."""
    r = arb(LEVEL_BITS)/level
    slope = level*arb(2).log()
    gamma = arb.const_euler()
    mass = LEVEL_BITS*arb(2).log()+gamma
    for order in range(1, 4):
        if r <= order:
            continue

        def integrand(t, analytic):
            if analytic and not t.real > order-1:
                return acb('nan')
            density = acb(1)
            if order >= 2:
                density = (t-1).log()
            if order == 3:
                density = density**2/2+(1/(t-1)).polylog(2)-arb.pi()**2/12
            return (slope*(r-t)+gamma)*density/t

        integral = acb.integral(integrand, order, r, abs_tol=arb(2)**-90,
                                rel_tol=arb(2)**-90)
        assert integral.imag.contains(0)
        mass += (-1)**order*integral.real
    return (mass-arb('.00001'))/arb(2).log()


def physical():
    error_check()
    density = wheel_density()
    maximum = 2**26
    for draws, practical in ((4, 32_000_000), (3, 41_000_000), (2, 74_000_000)):
        def bound(level, order):
            if 4*level < LEVEL_BITS:
                return arb(0)
            return net(draws, maximum, effective(level, order), density)

        original = first_feasible(LEVEL_BITS, lambda l: net(draws, maximum, l, density))
        first = first_feasible(LEVEL_BITS, lambda l: bound(l, 1))
        improved = first_feasible(LEVEL_BITS, lambda l: bound(l, 3))
        print('draws, original, first-order, third-order', draws, original, first, improved)
        print('neighboring net floors', float(bound(improved-1, 3)), float(bound(improved, 3)))
        assert improved <= first <= original
        for check in (improved-1, improved, practical):
            other = independently_integrated(check)
            assert other.overlaps(effective(check)) and other.rad() < arb(2)**-53
            assert (net(draws, maximum, other, density) > arb('.5')) == (check >= improved)
        level = effective(practical)
        width = first_feasible(maximum, lambda n: net(draws, n, level, density))
        rounded = ((width+2**20-1)//2**20)*2**20
        print('practical level, effective, minimum width, rounded width, net',
              practical, float(level), width, rounded, float(net(draws, rounded, level, density)))
        calendar(draws, rounded, 2*START_BITS+128)


def miniature(limit, cutoff, step):
    """Compare full inclusion-exclusion, direct smooth support and primitive tones."""
    assert cutoff**4 > limit
    flags = bytearray([1])*(limit+1)
    primes = []
    for p in range(2, limit+1):
        if flags[p]:
            primes.append(p)
            if p*p <= limit:
                flags[p*p::p] = bytes((limit-p*p)//p+1)
    large = [p for p in primes if p > cutoff]
    smooth = bytearray([1])*(limit+1)
    for p in large:
        smooth[p::p] = bytes(limit//p)
    scale = lcm(*range(1, limit+1))
    harmonic = [0]
    for d in range(1, limit+1):
        harmonic.append(harmonic[-1]+scale//d)
    exact = sum(scale//d for d in range(1, limit+1) if smooth[d])
    # At most three distinct primes exceed the cutoff in any one integer.
    totals = [harmonic[-1], 0, 0, 0]

    def append(start, depth, divisor):
        for i in range(start, len(large)):
            next_divisor = divisor*large[i]
            if next_divisor > limit:
                break
            assert harmonic[limit//next_divisor] % next_divisor == 0
            totals[depth] += harmonic[limit//next_divisor]//next_divisor
            if depth < 3:
                append(i+1, depth+1, next_divisor)

    append(0, 1, 1)
    assert totals[0]-totals[1]+totals[2]-totals[3] == exact
    assert totals[0]-totals[1] <= exact
    allowed = [p for p in primes if p <= cutoff and step % p]
    groups = [group for count in range(len(allowed)+1)
              for group in combinations(allowed, count) if prod(group) <= limit]
    denominators = [prod(p-1 for p in group) for group in groups]
    peak = sum(Fraction(1, d) for d in denominators)
    density = Fraction(sum(gcd(i, step) == 1 for i in range(step)), step)
    assert peak >= density*Fraction(exact, scale)
    period = prod(allowed)
    energy = Fraction(0)
    for n in range(period):
        # mu(b)c_b(n) = product of (1-p) over common primes.
        value = sum(Fraction(prod(1-p for p in group if n % p == 0), d)
                    for group, d in zip(groups, denominators))
        if gcd(n, period) == 1:
            assert value == peak
        energy += value*value
    assert energy == period*peak
    print('toy limit, cutoff, step, period, denominators, triple correction',
          limit, cutoff, step, period, len(groups), float(Fraction(totals[3], scale)))
    return totals[3] > 0


if __name__ == '__main__':
    with ctx.workprec(180):
        physical()
    assert miniature(1024, 6, 2)
    assert not miniature(256, 5, 6)
    assert miniature(3000, 8, 6)
