"""Prime-grid sampling in a short interval above an exact power of two."""
from math import gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_seed_bounds import step_distribution
from grid_reciprocal_flat import BITS, LEAVES, LOWER, N, T, UPPER
from grid_reciprocal_strip_bounds import M, SIDE_PERIOD, estimate, spectral_bound


GAP = 6_500_000
LENGTH = N - GAP
MIN_W = LENGTH - 41 - UPPER
SMALL_Y, LARGE_Y = 148_820_000, 149_030_000
SIEVE_BITS = 107_350_000
ANY_ROWS, ROWS = 960, 1103


def short_interval():
    """Uniform prime-count error on every allowed subinterval, before AP selection."""
    two = arb(2)
    log_x = N*two.log()
    high = log_x + two.log()
    assert 100_000_000 < log_x/arb(10).log() < high/arb(10).log() < 100_000_001
    # Cully-Hugill and Johnston, Thm 1.3 and (5.5). t = log(2T), with
    # the actual truncation height selected by the theorem in [T,2T].
    height_bits = GAP + 160
    t = (height_bits+1)*two.log()
    assert log_x > 1000 and 51 < high**2 < two**height_bits
    assert 2*height_bits + 6 < N
    w = log_x - 8*t/3 - 2*t.log()
    nu = 1/(arb("53.989")*t**(arb(2)/3)*t.log()**(arb(1)/3))
    assert w > 0 and 0 < nu < arb("0.4")
    zeros = (t*(t-2*log_x/5).exp() + 40*high*t**3*(-nu*w).exp()/w
             + 12*t**2*(-nu*log_x).exp())
    remainder = 8*high*two**(N-height_bits-LENGTH+41)
    powers = 4*high**2*two**(N//2-LENGTH+41)
    assert zeros < arb("0.000047318") and remainder+powers < two**-88
    print("Zero sum, explicit formula remainder and prime powers", zeros, remainder, powers)
    return zeros+remainder+powers


def distribution():
    """Localized character bound, divided by the smallest admissible interval length."""
    two = arb(2)
    alpha = arb("0.85")
    duplicate = step_distribution(alpha)
    assert (N, BITS, LEAVES) == (332_192_810, 512, 216_697)
    assert 3*LOWER > N+1 and 1000*UPPER < 334*N and UPPER < 2**27
    assert 2+(N+2)*two.log() < 2**28
    # Exponents of the four terms in the localized Vaughan bound. The
    # smallest possible nontrivial conductor is 2^511, and U=X^0.124.
    log_u = arb("0.124")*N
    assert log_u > GAP+2
    exponents = (
        (3-alpha)*UPPER + 2*log_u - LENGTH,
        -alpha*511,
        (1-alpha)*UPPER - (log_u-GAP)/2,
        (2-alpha)*UPPER - N//2 + GAP,
    )
    assert exponents[0] < -4_000_000 and exponents[1] < -434
    assert exponents[2] < -600_000 and exponents[3] < -31_000_000
    relative = two**(41+27+20+6*28) * sum(two**e for e in exponents)
    relative += two**(UPPER-LENGTH+41)*(N*two.log())
    assert relative < two**-178
    bad_step = duplicate + relative*two**80
    # One random base in [1,n-1] per label, including any unvisited indices.
    witness = M*T*LEAVES*two**-511
    single = M*T*((1+(N+1)*two.log()/2)*two**-511
                  + two**(N//2+1-511-MIN_W))
    assert witness < two**-450 and single < two**-440
    assert bad_step < two**-97 and bad_step+witness+single < two**-37
    print("Log2 conductor bounds, expectation and bad-step probability",
          exponents, relative, bad_step)


def wheel():
    """Locate the first primorial too large for the prescribed short window."""
    two = arb(2)
    assert 122_568_683 < SMALL_Y < LARGE_Y < 2**28
    assert T+1 < 2**13 and T < SMALL_Y
    assert MIN_W == 214_743_905
    theta_high = SMALL_Y*(1+arb("0.05")/arb(SMALL_Y).log()**2)
    theta_low = LARGE_Y*(1-arb("0.05")/arb(LARGE_Y).log()**2)
    assert theta_high < MIN_W*two.log() and theta_low > (LENGTH-LOWER)*two.log()

    def mertens(y, sign):
        log_y = arb(y).log()
        error = arb("0.025")/log_y**2 + 1/(15*log_y**3) + 1/(2*arb(y))
        return (arb.const_euler()+sign*error).exp()*log_y

    low = mertens(SMALL_Y, -1)
    high = mertens(LARGE_Y, 1)
    assert arb("33.51396115") < low < high < arb("33.52189") < arb("33.575")
    print("Wheel cutoff interval, lower and upper ratios", SMALL_Y, LARGE_Y, low, high)
    return low, high


def campaign():
    two = arb(2)
    error = short_interval() + two**-80
    assert error < arb("0.00005")
    distribution()
    low, high = wheel()
    assert 2*LEAVES/(two**511-1) < two**-492
    lower = T*low*(1-error)/((N+1)*two.log())
    upper = T*high*(1+error)*(1+two**-492)/(N*two.log())
    log_z = SIEVE_BITS*two.log()
    rounding = high*(1+log_z)**2 * two**(2*SIEVE_BITS-MIN_W)
    assert rounding < two**-43000
    pair = 2*high**2*(1+two**-492)**2/log_z**2 + rounding
    factorial = T*(T-1)*pair
    print("Prime mean bounds, second factorial moment bound", lower, upper, factorial)
    values = arb("0.00072770"), arb("0.00072797"), arb("0.000010146")
    assert 0 < values[0] < lower < upper < values[1] and factorial < values[2]
    rate = arb("33.575")*spectral_bound()/M
    _, first = estimate(ANY_ROWS, False, rate, *values)
    _, locator = estimate(ROWS, True, rate, *values)
    assert first > arb("0.5001593838") and locator > arb("0.5001524937")
    assert ANY_ROWS*T == 4_800_000 and ROWS*T == 5_515_000
    assert ROWS*T < SIDE_PERIOD == 5_525_003 and gcd(SIDE_PERIOD, 6) == 1
    angle = arb.pi()/SIDE_PERIOD
    noise = two.sqrt()*two**-42 + ROWS*T*(arb(SMALL_Y)**-3 + two**(-3*N//2))
    separation = 4*(angle/2).sin()*angle.sin()
    assert 2*noise < separation < 4*(angle/2).sin()*(3*angle/2).sin()
    assert separation < 2*(angle/6).sin() < 2*(angle/2).sin()
    print("Locator error and half-separation", noise, separation/2)


def reduce_square(value, n, bits, gap, tail, reciprocal, mask):
    """One reciprocal reduction with a shorter quotient product."""
    square = value*value
    high = square >> bits
    estimate_m = ((high >> gap)*reciprocal) >> (bits-gap)
    residue = (square & mask) + (estimate_m << bits) - (high-estimate_m)*tail
    while residue < 0:
        residue += n
    return residue


def boxes():
    """Check the localized dyadic slices against the exact divisor ranges."""
    checked = 0
    for bits in (11, 13, 15):
        x = 1 << bits
        for scale in (4, 8, 16):
            top = x+x//scale
            for j_log in range(bits):
                first = 1 << j_log
                for k_log in range(bits):
                    second = 1 << k_log
                    if min(first, second) < scale or not x < 4*first*second <= 4*top:
                        continue
                    width = first//scale
                    multiplicities = [0]*second
                    for start in range(first, 2*first, width):
                        lower = max(second, (x+start+width-1)//(start+width))
                        upper = min(2*second-1, top//start)
                        assert (upper-lower)*scale <= 8*second
                        for k in range(lower, upper+1):
                            multiplicities[k-second] += 1
                        for j in range(start, start+width):
                            assert lower <= max(second, (x+j-1)//j)
                            assert upper >= min(2*second-1, top//j)
                        checked += 1
                    assert max(multiplicities) <= 6
    print("Dyadic support slices", checked)


def control():
    """Exhaust a translated toy grid and all reductions at several tiny widths."""
    bits, gap, width = 24, 3, 4
    x = 1 << bits
    factors = 29, 31
    q = prod(factors)
    primes = 2, 3, 5, 7
    wheel_size = prod(primes)
    origin = (x-1)//q
    length = q*wheel_size*(width+1)
    assert length <= x >> gap < length*11 and q**3 > 2*x
    step, shift = 13, 47
    roots = [(-(1+q*(origin+shift))*pow(q*step, -1, p)) % p for p in primes]
    rows = positions = hits = 0
    for t in range(wheel_size):
        c = (shift+step*t) % wheel_size
        accepted = all(t % p != r for p, r in zip(primes, roots, strict=True))
        assert accepted == (gcd(1+q*(origin+c), wheel_size) == 1)
        rows += accepted
        labels = [1+q*(origin+c+wheel_size*d) for d in range(1, width+1)]
        for n in labels:
            assert x < n < x+(x >> gap)
            prime = bool(fmpz(n).is_prime())
            assert accepted or not prime
            if accepted:
                positions += 1
                hits += prime
                assert gcd(n, prod(labels)//n) == 1
                assert prime == any(verify(n, factors, a) for a in range(2, 15))
    assert (rows, positions, hits) == (48, 192, 62)
    print("Toy rows, positions and proven primes", rows, positions, hits)

    tests = 0
    for bits in range(4, 10):
        x = 1 << bits
        for gap in range(2, bits):
            for tail in range(1, x >> gap, 2):
                n = x+tail
                reciprocal = x*tail//n
                for value in range(n):
                    actual = reduce_square(value, n, bits, gap, tail, reciprocal, x-1)
                    assert actual == value**2 % n
                    tests += 1
    assert tests == 93_630
    print("Exhaustive scalar reductions", tests)


def timings():
    """Paired native-integer arithmetic, excluding reciprocal precomputation."""
    rng = Random(573)
    for bits in (16_384, 65_536, 262_144):
        gap = GAP*bits//N
        x = fmpz(2)**bits
        start = fmpz(rng.getrandbits(bits))
        tail = fmpz(rng.getrandbits(bits-gap)) | 1
        n = x+tail
        reciprocal = x*tail//n
        dense = (tail << gap) | 1
        dense_n = x+dense
        cases = (
            (n, bits, gap, tail, reciprocal, x-1),
            (n, bits, 0, tail, reciprocal, x-1),
            (dense_n, bits, 0, dense, x*dense//dense_n, x-1),
        )
        samples = [[] for _ in range(4)]
        repeats = 12
        expected = (pow(start, 1 << repeats, n), pow(start, 1 << repeats, dense_n))
        for trial in range(6):
            order = range(4) if trial % 2 == 0 else reversed(range(4))
            for i in order:
                value = start
                began = process_time()
                if i == 3:
                    for _ in range(repeats):
                        value = value*value % n
                else:
                    for _ in range(repeats):
                        value = reduce_square(value, *cases[i])
                samples[i].append((process_time()-began)*1e6/repeats)
                assert value == expected[int(i == 2)]
        print("Bits, gap, median CPU us: short, same n full, dense full, plain remainder",
              bits, gap, [round(median(v), 3) for v in samples])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    ctx.prec = 192
    boxes()
    control()
    campaign()
    timings()
