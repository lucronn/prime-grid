"""Cancellation and ordinary divisor sampling for the octic prime signal."""

from itertools import product
from math import prod
from time import process_time

from flint import acb, arb, ctx, fmpz

from grid_octic import COUNT, LAST, R
from grid_octic_batch import BITS, PAIR_BITS

N_LABELS = 6_072_399
T = BITS


def numerical_checks():
    pi = arb.pi()
    log2 = arb(2).log()
    assert 8*(R+27)+4 == T+3 and 8*(R+29)+5 == T+20
    assert 2**28 < LAST < 2**29 and COUNT < LAST
    max_mass = T+20+7*PAIR_BITS
    assert max_mass == T+11_570
    assert max_mass+PAIR_BITS < 2*T and 3*(T+20) < 4*T
    distinct = N_LABELS*T//max_mass+1
    assert distinct == 6_072_188
    assert 3*PAIR_BITS*2**16 < T
    assert 3**8 > 2**8*9
    assert all((m+1)**8 >= 9**m for m in range(1, 9))

    # Exponential terms in the full disk, including both sample circles.
    radius = 30
    low, high = T+12-radius, T+12+radius
    assert (arb(T+20)/low)**2 < arb("1.0000003")
    assert 2*arb(radius)/low < arb("0.0000002")
    assert (-arb("1.0000003")).exp() > arb("0.000001")
    factor = arb("0.99999")
    assert arb("0.999999")*(arb(T)/high)**2 > factor
    tradeoff = factor*pi**2*N_LABELS**2/(8*log2)
    assert tradeoff > 65_600_000_000_000
    assert tradeoff/(1024*N_LABELS) > 10_550
    print("Minimum distinct primes, cancellation times log2(divisor count)", distinct, tradeoff)

    # One prime label gives a uniformly small normalized sum.
    attenuation = pi**2*28*(N_LABELS-1)/(8*T)
    angle = 10*pi/T
    disk = (39*pi/(2*low)).sinh()*(-factor*attenuation).exp()
    real = angle*(-attenuation).exp()
    assert disk < arb("9.9e-8") and real < arb("5.1e-8")
    assert (2*attenuation).sinh() > 1
    ratio = 1/angle.tan()**2
    assert ratio > 111_800_000_000_000
    print("Normalized magnitude ceilings, disk and real", disk, real)
    print("Variance / squared mean lower bound at one or more primes", ratio)

    # The other source of variance is distance from a multiple of pi.
    second = (1-(-9*pi**2*distinct/(2*T*T)).exp())/2
    third = 2*arb(3).sqrt()*log2
    assert second > arb(2)**-30 and third < arb("2.402")
    assert second.sqrt()/third > arb(2)**-17
    # Bounds for absolute cosine terms on the two proposed sample circles.
    assert 22*(T+22)+radius**2 < 23*T and radius**2 < T-2
    assert 14**2-11**2 > 8**2 and 64**2-56**2 > (3*8)**2
    near_real = (1-(-pi**2*distinct/(2*high**2)).exp())/2
    assert near_real.sqrt()/third > arb(2)**-18
    assert second.sqrt()/(third*(1+(arb(23)/8)**2).sqrt()) > arb(2)**-18
    assert (1+ratio).sqrt()/third > 4_300_000
    central = (third**(arb(1)/3)*(1+1/ratio).sqrt()+1/ratio.sqrt())**3
    assert central < arb("2.41") and arb("0.56")*central < arb("1.36")
    print("Second moment lower bound, standardized third absolute moment ceiling", second, central)

    # Bound the increasing Gaussian term at the upper endpoint and the
    # decreasing Berry-Esseen error at the lower endpoint of each range.
    for left, right, target in ((1000, 10**6, "0.544"),
                                (10**6, 10**12, "0.544"),
                                (10**12, 10**12, "0.538"),
                                (10**12, 3*10**14, "0.95")):
        normal = (1+(angle.tan()*(arb(right)/2).sqrt()).erf())/2
        upper = normal+arb("1.36")/arb(left).sqrt()
        assert upper < arb(target)
        print("Sample range, sign success ceiling", left, right, upper)


def normalized_product(factors, z):
    result = 1
    for p, e in factors:
        x = arb.pi()*arb(p).log()/(2*arb(2).log()*z)
        result *= ((e+1)*x).sin()/((e+1)*x.sin())
    return result


def direct(factors):
    """Use all divisors on a small scale, including repeated and skewed factors."""
    assert all(fmpz(p).is_prime() and p % 48 in (1, 7) for p, _ in factors)
    modulus = prod(p**e for p, e in factors)
    choices = [[p**i for i in range(e+1)] for p, e in factors]
    divisors = [prod(terms) for terms in product(*choices)]
    phases = [arb.pi()*(arb(d)/arb(modulus).sqrt()).log()/arb(2).log() for d in divisors]
    count = len(divisors)
    real = arb(32)
    values = [(phase/real).cos() for phase in phases]
    mean = sum(values)/count
    second = sum(y*y for y in values)/count
    third = sum(abs(y)**3 for y in values)/count
    assert mean.overlaps(normalized_product(factors, real))
    assert second.overlaps((1+normalized_product(factors, real/2))/2)
    assert third < arb("2.402")*second*second.sqrt()
    assert (mean < 0) == (sum(int(p > 2**32) for p, _ in factors) % 2 == 1)
    z = acb(real+arb(2)**-20, arb(2)**-20)
    explicit = sum((phase/z).cos() for phase in phases)/count
    assert explicit.overlaps(normalized_product(factors, z))
    bound = arb("0.99999")*arb.pi()**2*(arb(modulus).log()/arb(2).log())**2
    assert -abs(explicit).log()*8*real**2*arb(count).log()/arb(2).log() > bound
    return count, second < arb(1)/4


def controls():
    small = (
        ((97, 1), (4294967377, 1)),
        ((4294967143, 1), (4294967377, 1), (4294967569, 1)),
        ((97, 4), (103, 2), (193, 3), (241, 1)),
        ((97, 2), (103, 2), (193, 1), (4294967377, 1)),
        ((4294967143, 1), (4294967377, 1), (65521, 2)),
    )
    counts, low_moments = zip(*(direct(factors) for factors in small))
    assert 0 < sum(low_moments) < len(small)
    print("Small grids, explicit divisors, low second moments", len(small), sum(counts),
          sum(low_moments))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.prec = 192
    ctx.threads = 1
    numerical_checks()
    controls()
    print("CPU seconds", round(process_time()-start, 3))
