"""Selection bounds after adaptive CRT queries and a public exclusion table."""
from fractions import Fraction
from math import factorial, gcd, isqrt, prod

from flint import arb, ctx, fmpz
import numpy as np

from grid_radial_common_budget import BANDWIDTH, YEAR
from grid_reciprocal_flat import BITS, LARGE_Y, LEAVES, LOWER, MIN_W, N, SMALL_Y, T, TRIALS
from grid_strip_holdout import small_primes


LOW = 100_000_000
HIGH = 150_000_000
MIN_HIDDEN = 2_000
MAX_HIDDEN = 100_000
TESTS = 365


def prime_sums():
    """Bound the wheel ratio and the number of coordinates exposed by the table."""
    assert (SMALL_Y, LARGE_Y) == (153_330_000, 153_530_000)
    assert TRIALS == 50_000 and HIGH < SMALL_Y
    initial = 65_536
    primes = list(small_primes(initial))
    ratio = arb(prod(primes))/prod(p-1 for p in primes)
    divisors = [p for p in primes if 2 < p <= isqrt(LARGE_Y)]
    block = 1 << 20
    scale = 1 << 63
    total = count = hidden_sum = hidden_count = 0
    for start in range(initial+1, LARGE_Y, block):
        stop = min(start+block, LARGE_Y+1)
        flags = np.ones((stop-start+1)//2, dtype=np.bool_)
        for p in divisors:
            flags[(-start*pow(2, -1, p)) % p::p] = False
        values = 2*np.flatnonzero(flags).astype(np.uint64) + start
        assert len(values)*(scale//start) < 2**64
        first = np.uint64(scale)//values
        second = first//values
        total += int(first.sum()) + int((second//2).sum()) + int((second//values//3).sum())
        count += len(values)
        band = (LOW <= values) & (values <= HIGH)
        hidden_count += int(band.sum())
        hidden_sum += int(first[band].sum())
    assert count+len(primes) == 8_631_583 and hidden_count == 2_682_941
    assert total == 4_889_847_116_630_832_543 and hidden_sum == 200_819_954_675_192_638
    log_upper = arb(total+3*count)/scale + arb(1)/(4*initial**3)
    upper = ratio*log_upper.exp()
    exposed = TRIALS*arb(hidden_sum+hidden_count)/scale
    assert upper < arb("33.572259") and exposed < arb("1088.648")
    print("Wheel ratio and mean revealed by the table, upper bounds", upper, exposed)


def width_tail():
    """Rule out 366 distinct dense labels except on a small overlap event."""
    two = arb(2)
    count = TESTS+1
    depth = N-BITS-1
    available = 8*BANDWIDTH*YEAR//(2*depth) + 8*count
    pairs = count*(count-1)//2
    assert (depth, available) == (332_192_297, 121_514_199_267)
    assert TESTS*N < available < count*N - 1000*pairs
    assert T+1 < 2**13 and MIN_W > 64
    width = N+28-LOWER+13
    assert width == 221_460_684
    # Exact inclusion-exclusion over all hidden coordinates for one divisor.
    assert (1+TRIALS)*2**10 < LOW-TRIALS
    delta = two**(-10*MIN_HIDDEN)
    x = arb(SMALL_Y)**(-arb(3)/4)
    log_product = width*two.log()*x/((1-x)*arb(SMALL_Y).log())
    assert log_product < 9*two.log()
    large = width*(two**-1000+delta)
    medium = two**(-250+9) + two**2000*delta
    assert 2*pairs*(large+medium) < two**-220
    print("Charged depth, available bits, log2 divisor product upper",
          depth, available, log_product/two.log())


def sieve_constants():
    """Verify the harmonic lower bound and one affine denominator for all L."""
    two = arb(2)
    log_limit = arb(10**6)
    # Bonferroni through 49 primes. Sum errors of the harmonic endpoints
    # and bound the omitted formal series by twice its first majorant.
    endpoint = 2*50*arb(LARGE_Y)**49*two**-2000
    tail = 2*(log_limit+1+50*20)*4**50/factorial(50)
    assert arb(LARGE_Y).log() < 20 and arb(34).log() < 4
    assert endpoint < two**-600 and tail < two**-90
    bonus = arb.const_euler()+arb(SMALL_Y).log()-1-34*(endpoint+tail)
    assert bonus > arb("18.4")
    # Even omitting the 1 mod r primes for every r | q costs very little.
    assert BITS == 512 and LEAVES == 216_697
    correction = two**-492 + LEAVES*(1+log_limit)*two**-511
    assert 2*correction < two**-470
    fraction = arb(TRIALS)/LOW
    assert 2000*TRIALS == LOW
    log_z_slope = (arb(LOW).log()+(1-fraction).log())/2 - fraction
    mean_slope = fraction*arb(LOW).log()
    # log Z is affine increasing. The ratio below is decreasing in L.
    log_z_min = MIN_HIDDEN*log_z_slope - 13*two.log()
    assert MAX_HIDDEN*log_z_slope < log_limit
    assert log_z_min > 2000*two.log() and arb(HIGH).log() < log_z_min
    short = MIN_HIDDEN*mean_slope/(log_z_min-2000*two.log())
    assert arb("18.4")*(1-short) > arb("18.3")
    slope = log_z_slope - mean_slope
    intercept = arb("18.3")-13*two.log()
    assert slope > 9 and intercept > 9
    print("Effective log denominator, slope and intercept", slope, intercept)
    return slope, intercept


def bounds():
    prime_sums()
    width_tail()
    slope, intercept = sieve_constants()
    two = arb(2)
    coefficient = arb("33.572259")*(1+two**-470)
    rounding = two**-26
    for length, target in ((2662, None), (2663, "0.49996155"),
                           (10_000, "0.13318079"), (100_000, "0.01332419")):
        single = coefficient/(slope*length+intercept) + rounding
        yearly = TESTS*single + two**-220
        assert MIN_HIDDEN <= length <= MAX_HIDDEN
        if target is None:
            assert yearly > arb("0.5")
        else:
            assert yearly < arb(target)
        print("Hidden coordinates, per pass and annual upper", length, single, yearly)

    # A query allowance may leave known coordinates unqueried. Average
    # the reciprocal denominator over the number of exposed columns.
    mean = arb("1088.648")
    minimum = slope*MIN_HIDDEN+intercept
    for unqueried, target in ((3751, None), (3752, "0.49999757"),
                              (10_000, "0.14945732"), (100_000, "0.01347085")):
        cutoff = unqueried-MIN_HIDDEN
        assert mean < cutoff and unqueried <= MAX_HIDDEN
        large = (cutoff-mean-cutoff*(cutoff/mean).log()).exp()
        center = (unqueried-mean)*slope+intercept
        reciprocal = 1/center + slope**2*mean/(center**2*minimum)
        yearly = TESTS*(coefficient*reciprocal+rounding) + two**-220 + large
        if target is None:
            assert yearly > arb("0.5")
        else:
            assert yearly < arb(target)
        print("Unqueried columns, annual upper", unqueried, yearly)


def check_weights(classes, blocked, level):
    """Audit a multiple-root sieve on a complete list of lifts."""
    factors = {}
    for f in range(1, level+1):
        support = [p for p in classes if f % p == 0]
        if prod(support) == f:
            factors[f] = support
    h = {f: prod(Fraction(len(classes[p]), p-len(classes[p])) for p in primes)
         for f, primes in factors.items()}
    norm = sum(h.values())
    weights = {}
    for f, primes in factors.items():
        scale = prod(Fraction(p, p-len(classes[p])) for p in primes)
        tail = sum(h[g] for g in factors if f*g <= level and gcd(f, g) == 1)
        weights[f] = (-1)**len(primes)*scale*tail/norm
    assert weights[1] == max(map(abs, weights.values())) == 1
    main = 0
    error = 0
    for f, a in weights.items():
        for g, b in weights.items():
            modulus = f*g//gcd(f, g)
            roots = prod(len(values) for p, values in classes.items() if modulus % p == 0)
            main += a*b*Fraction(roots, modulus)
            error += roots
    direct = sum(sum(w for f, w in weights.items() if n % f == 0)**2 for n in blocked)
    assert main == 1/norm and abs(direct-main*len(blocked)) <= error
    assert direct >= blocked.count(1)


def control():
    """Reveal all ticket matches but keep the 7, 11, 13 columns genuinely hidden."""
    q, v, level = 101, 17, 99
    hidden = (7, 11, 13)
    tickets = (0, 2, 5)
    length = prod(hidden)
    step = 2*3*5
    wheel = step*length
    others = [p for p in small_primes(level) if p > max(hidden)]
    cases = admitted = survived = primes = 0
    for start in range(step):
        if gcd(1+q*start, step) != 1:
            continue
        for d in (1, 4):
            classes = {p: {(-(v*start+t+v*pow(q, -1, p))*pow(v*step, -1, p)) % p
                           for t in tickets} for p in hidden}
            first = 1+q*(start+wheel*d)
            for p in others:
                classes[p] = {-first*pow(q*step, -1, p) % p}
            eligible = 0
            blocked = []
            for x in range(length):
                c = start+step*x
                z = v*c % wheel
                n = first+q*step*x
                allowed = all((v+q*(z+t)) % p for t in tickets for p in hidden)
                bad = prod(p for p, roots in classes.items() if x % p in roots)
                assert (bad == 1) == (allowed and gcd(n, prod(others)) == 1)
                blocked.append(bad)
                eligible += allowed
                if allowed and fmpz(n).is_prime():
                    primes += 1
                    assert bad == 1
            assert eligible == prod(p-len(tickets) for p in hidden)
            check_weights(classes, blocked, level)
            cases += 1
            admitted += eligible
            survived += blocked.count(1)
    assert (cases, cases*length, admitted, survived, primes) == (16, 16016, 5120, 3221, 1701)
    print("Toy experiments, lifts, admissible, survivors, primes",
          cases, cases*length, admitted, survived, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    control()
    bounds()
