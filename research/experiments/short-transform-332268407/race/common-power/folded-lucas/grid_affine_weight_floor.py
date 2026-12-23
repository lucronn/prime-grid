"""Lower bounds on the weight of admissible squarefree cofactors."""
from math import prod

from flint import arb, ctx

from grid_affine_depth import N, TWO
from grid_affine_distinct import split_moments, split_sieve
from grid_strip_holdout import small_primes


PRIME_BITS = 34_000_000
COFACTOR_BITS = N - PRIME_BITS
DEGREE = 128


def harmonic_error(bits):
    """Error in the sum of 128/p above 2^bits from partial summation."""
    low = bits*TWO.log()
    return arb(DEGREE)/840*(1/low+2/low**2)


def weight_floor(screen, weight, early):
    """Return an interval for the explicit lower bound, including the prime-count ratio."""
    start = max(33, screen)
    assert screen in (22, 76) and start < 511 < 512 < COFACTOR_BITS
    alpha = arb(weight)/DEGREE
    log_two = TWO.log()
    harmonic = (arb(COFACTOR_BITS)/start).log()-harmonic_error(start)
    if screen == 22:
        harmonic += early
    # Remove every 512-bit split prime, independently of the random product q.
    harmonic -= (arb(512)/511).log()+harmonic_error(511)
    square_sum = TWO**(-2*screen)+TWO**(-screen-8)
    product_floor = (alpha*harmonic-weight**2*square_sum/2).exp()

    # The log-weighted prime tail has an additive error below 20 bits.
    error = DEGREE*((arb(COFACTOR_BITS)/33).log()+2/(33*log_two))/(840*log_two)
    assert error+33*arb("0.406") < 20
    epsilon = arb(20)/COFACTOR_BITS
    overflow = alpha*(alpha*(1+epsilon)+epsilon)
    assert 1/arb(DEGREE)+1/(840*PRIME_BITS*log_two) < 1
    crossing = 2*weight/(PRIME_BITS*log_two)
    retained = product_floor*(1-overflow-crossing)
    ratio = (1-TWO**-25)*retained
    print("Screen, weight, product lower, overflow upper, collision upper, ratio lower",
          screen, weight, product_floor.str(13), overflow.str(12), crossing.str(10), ratio.str(13))
    return ratio


def finite_check():
    """Verify the leave-one-out and repeated-prime bounds by exact subset enumeration."""
    primes = [p for p in small_primes(128) if p > 8 and p % 4 == 1]
    weight = 2
    limit = 128
    x = 1024
    subsets = [(1, 1)]
    for p in primes:
        subsets = [(d, mass*p) for d, mass in subsets] + [
            (d*p, mass*weight) for d, mass in subsets]
    total = prod(p+weight for p in primes)
    assert sum(mass for _, mass in subsets) == total
    for p in primes:
        included = sum(mass for d, mass in subsets if d > limit and d % p == 0)
        shifted = sum(mass for d, mass in subsets if d*p > limit)
        assert included*(p+weight) <= weight*shifted
    collisions = sum(mass for d, mass in subsets if d <= limit and
                     any(d % p == 0 and x < d*p <= 3*x for p in primes))
    common = prod(primes)
    maximum = max(sum(weight*(common//p) for p in primes if x < d*p*p <= 3*x)
                  for d, _ in subsets)
    assert 0 < collisions*common <= total*maximum
    print("Exact subset check, primes and products", len(primes), len(subsets))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    assert N == 332_192_810 and 2**33 > 8_000_000_000
    finite_check()
    early, _, _ = split_moments(split_sieve(), 22)
    assert early > arb("0.4056874")
    for bits, c, minimum, maximum in (
            (22, 24, "20.93889074", "0.4959629"),
            (76, 26, "20.92022805", "0.4962786")):
        floor = weight_floor(bits, c, early)
        chance = 1-(1-1/floor)**14+TWO**-60
        assert floor > arb(minimum) and chance < arb(maximum) < arb("0.5")
        print("14-draw success upper", chance.str(13))
