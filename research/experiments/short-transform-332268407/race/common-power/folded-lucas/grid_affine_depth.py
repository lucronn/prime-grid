"""Prime and survivor moments for an affine line, with rigorous finite depth bounds."""
from math import prod

from flint import arb, ctx

from grid_circle_certified import FACTORS, N
from grid_radial_order_tree import BITS, HEIGHT, LEAVES
from grid_radial_seed_bounds import step_distribution
from grid_radial_smooth import conductor_mean
from grid_radial_smooth_pnt import MAX_SMALL_CONDUCTOR, estimates
from grid_strip_holdout import small_primes


W = prod(FACTORS)
M = 1 << 36
SHRINK = 1 << 18
RETRY_CUTOFF = 4096
D_BITS = 221_243_867
TWO = arb(2)
T4_YEAR_BYTES = 320_000_000_000*365*86400
TEST_BYTES = (N//8)*(N-LEAVES*BITS-64)


def primary():
    """Check the step distribution, the uniform discrepancy and the gap average."""
    estimates()
    # One positive sum bounds all auxiliary conductors e < 2^60.
    bad = step_distribution(arb("0.85")) + conductor_mean()*TWO**160
    assert W == 9_699_690 and W*M < 2**60 and HEIGHT == N+44
    assert 3*(BITS-1)*LEAVES > HEIGHT
    assert N - BITS*LEAVES - W.bit_length() - 54 > D_BITS
    assert SHRINK*M == 2**54 and 2*LEAVES/(TWO**511-1) < TWO**-492
    assert 6*TWO**(55-143) + TWO**(1+44+55-160) < TWO**-59
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+2)*TWO.log() < 100_000_001*arb(10).log()
    assert (1-TWO**-59)*N/(N+2) > 1-TWO**-26

    primes = list(small_primes(100_000))
    extra = [p for p in primes if p > 19]
    density = arb(W)/prod(p-1 for p in FACTORS)
    prime_mean = M*density/(N*TWO.log())
    gap = prod(1+arb(1)/(p*(p-1)) for p in extra)*(arb(1)/100_000).exp()
    assert gap < arb("1.01064")
    max_gap = prod(arb(p)/(p-1) for p in extra[:7])
    assert prod(extra[:8]) > M and max_gap < arb("1.234")
    exceptional = MAX_SMALL_CONDUCTOR//W+1
    assert exceptional == 2669 and 2*N*(1+TWO**-492)/D_BITS < arb("3.003")
    pair = (1+TWO**-18)*(1+TWO**-58)**2*(gap+arb("2.003")*max_gap/exceptional)
    assert pair < arb("1.01159")
    p_low = prime_mean*(1-TWO**-26)
    p_high = prime_mean*(1+TWO**-58)
    p_second = prime_mean**2*pair+p_high

    common = [p for p in extra if p <= RETRY_CUTOFF]
    assert prod(common).bit_length() < 6000
    retain = prod(1-arb(1)/p**2 for p in common)
    retain_low, retain_high = retain-TWO**-100, retain+TWO**-100
    bad += (1-retain_low)**10 + M*LEAVES*TWO**-511
    assert bad < TWO**-53
    print("Prime first moment bounds, second upper", p_low, p_high, p_second)
    print("Gap factor, prime pair factor, acceptance", gap, pair, retain)
    return density, gap, p_low, p_high, p_second, retain_high, bad


def mertens(bits):
    """Bounds for the primorial divided by its totient, at Y = 2^bits."""
    assert bits >= 28
    log_y = bits*TWO.log()
    err = arb("0.025")/log_y**2 + 1/(15*log_y**3) + TWO**(-bits-1)
    center = arb.const_euler()
    return (center-err).exp()*log_y, (center+err).exp()*log_y


def tail(bits, sieve_bits, dimension):
    """Rankin bound on Selberg weight left beyond the sieve level."""
    log_y = bits*TWO.log()
    mean = dimension*(1+2/log_y)
    level = arb(sieve_bits)/bits
    assert level > mean
    return (level-mean-level*(level/mean).log()).exp()


def survivors(bits, density, gap):
    """First moment lower via the least excluded prime, second upper via Selberg."""
    assert 28 <= bits <= 10_000_000 and bits % 2 == 0
    lower, upper = mertens(bits)
    # Mertens' lower estimate also applies to the split at sqrt(Y).
    half_lower = mertens(bits//2)[0] if bits >= 56 else None
    low = density/upper
    high = density*(1+TWO**-492)/lower
    assert 3*TWO**(2*110_000_000-D_BITS)*(1+110_000_000*TWO.log())**2 < TWO**-1000
    assert 4*TWO**(2*104_000_000+bits-D_BITS) < TWO**-1000
    one = tail(bits, 110_000_000, 1)
    two = tail(bits, 110_000_000, 2)
    one_upper = high/(1-one)+TWO**-1000
    pair_upper = high**2*gap/(1-two)+TWO**-1000
    second = M*one_upper+M**2*pair_upper

    # For p above the split, the ideal mass first removed is at most the
    # mass left at sqrt(Y). For the smaller cutoffs we can use 1 throughout.
    small = tail(bits//2, 104_000_000, 1)
    large = tail(bits, 104_000_000, 1)
    rest = density*(1+TWO**-492)/half_lower if half_lower is not None else arb(1)
    first = M*(low-small/(1-small)-rest*large/(1-large)-TWO**-1000)
    assert 0 < first and first**2 < second
    return first, second


def campaign(inputs, bits, draws):
    density, gap, p_low, p_high, p_second, retain_high, bad = inputs
    first, second = survivors(bits, density, gap)
    ratio = (p_second/second).sqrt()
    miss = (1-ratio)**draws
    # The tangent at one to the reciprocal hit probability dominates its
    # left endpoint. Unimodality of the derivative does the rest.
    assert draws >= 2 and 0 < ratio < 1
    assert draws*ratio < 2*(1-ratio)*(1-miss)
    lower = p_low**2*(1-miss)/(p_second*retain_high)-bad
    # For a distinct sample, the smallest remaining pool has size
    # max(0, S - draws + 1). Apply Hölder to the probability of missing.
    shift = draws-1
    smallest = first-shift
    squared = second-2*shift*first+shift**2
    assert smallest > p_high
    upper = 1-(1-p_high/smallest)**draws*smallest**2/(squared*retain_high)+bad
    assert 0 < lower < upper < 1
    print("Depth, draws, survivor low, second moment root, success interval",
          bits, draws, *(v.str(15) for v in (first, second.sqrt(), lower, upper)))
    return lower, upper


def traffic_limit(inputs, years):
    """Optimistic upper odds for any preselected cutoff in the explicit sweep model."""
    available = T4_YEAR_BYTES*years
    limits = []
    for depth in range(72, 87, 2):
        # Price the lower endpoint, but grant the odds at the higher one.
        bits = depth-2
        log_y = bits*TWO.log()
        primes = (1-arb("0.05")/log_y**2)*TWO**bits/log_y
        screen_bytes = (primes-len(FACTORS))/8 if depth > 72 else arb(0)
        if screen_bytes > available:
            break
        budget = (available-screen_bytes)/TEST_BYTES
        draws = int(budget.floor().unique_fmpz())
        assert draws >= 2
        limits.append(campaign(inputs, depth, draws)[1])
    assert limits and screen_bytes > available
    print("Years, maximum probability upper", years, max(limits))
    return max(limits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    inputs = primary()
    for depth, count in ((30, 4_335_000), (40, 3_250_000), (46, 2_820_000),
                         (64, 2_030_000), (4096, 31_720), (1_000_000, 130)):
        assert campaign(inputs, depth, count)[0] > arb("0.50")
    assert campaign(inputs, 46, 2_800_000)[1] < arb("0.50")
    assert campaign(inputs, 9_000_000, 14)[1] < arb("0.49992")
    assert campaign(inputs, 9_040_000, 14)[0] > arb("0.50057")
    assert traffic_limit(inputs, 1) < arb("0.000756")
    assert traffic_limit(inputs, 1500) < arb("0.49415")
