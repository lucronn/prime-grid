"""An arithmetic progression of 5,000 positions on a squarefree primorial wheel."""
from collections import Counter
from math import comb, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_seed_bounds import discrepancy, step_distribution
from grid_radial_walk import saved_step
from grid_reciprocal_star_bounds import MAX_BITS, TRIALS, spectrum
from grid_reciprocal_template import PERIOD, Z_BITS, separation
from grid_reciprocal_wide import BITS, HEIGHT, LEAVES, LOWER, N, T, UPPER


SMALL_Y = 153_330_000
LARGE_Y = 153_530_000
SAVED_Y = 153_437_741
ANY_ROWS = 957
ROWS = 1098
COUNT = ROWS*T
MIN_W = N-UPPER


def wheel_bounds():
    """Locate the crossing for every q, then use partial summation for the ratio."""
    two = arb(2)
    assert 122_568_683 < SMALL_Y < LARGE_Y < 2**28
    assert T < SMALL_Y and 3*LOWER > HEIGHT == N+44
    assert MIN_W == 221_243_946 and N+28-LOWER < MAX_BITS
    assert T+1 < 2**13 and (T+1)*2**64 < 2**77
    assert N*two.log() > 100_000_000*arb(10).log()
    assert (N+41)*two.log() < 100_000_013*arb(10).log()
    lower_log, upper_log = arb(SMALL_Y).log(), arb(LARGE_Y).log()
    theta_upper = SMALL_Y*(1+arb("0.05")/lower_log**2)
    theta_lower = LARGE_Y*(1-arb("0.05")/upper_log**2)
    assert theta_upper < (N-UPPER)*two.log()
    assert theta_lower > (N-LOWER)*two.log()

    def mertens(x, sign):
        log_x = arb(x).log()
        error = arb("0.025")/log_x**2 + 1/(15*log_x**3) + 1/(2*arb(x))
        return (arb.const_euler() + sign*error).exp()*log_x

    lower = mertens(SMALL_Y, -1)
    upper = mertens(LARGE_Y, 1)
    assert arb("33.56713977") < lower < upper < arb("33.57485475")
    print("Prime cutoff bounds and W/phi(W) bounds", SMALL_Y, LARGE_Y, lower, upper)
    return lower, upper


def moments():
    """One uniformly admissible row at fixed good q."""
    two = arb(2)
    c_min, c_max = wheel_bounds()
    log_low = (N-1)*two.log()
    assert log_low > arb(122_568_683).log()
    relative = arb("0.05")*(2*T+1)/log_low**2 + two**(45-100)
    assert relative < two**-45
    assert 2*LEAVES/(two**(BITS-1)-1) < two**-492
    mean = T*c_min*(1-two**-45)/(HEIGHT*two.log())
    upper = T*c_max*(1+two**-45)*(1+two**-492)/log_low
    log_z = Z_BITS*two.log()
    rounding = c_max*(1+log_z)**2*two**(2*Z_BITS-MIN_W)
    assert Z_BITS == 110_600_000 and rounding < two**-43000
    pair = 2*c_max**2*(1+two**-492)**2/log_z**2 + rounding
    factorial = T*(T-1)*pair
    assert 0 < factorial < mean < upper < arb("0.00073")
    print("Relative theta error, mean bounds and ordered pair upper",
          relative, mean, upper, factorial)
    return mean, upper, factorial


def star_loss(rows, categories):
    """Squared spectrum, acceptance ratio and shared cap at the new wheel size."""
    rate = arb("5.937e-11")*arb("33.6")
    u = arb("0.00073")
    fraction = arb("0.9")
    expected = TRIALS*fraction/arb("33.6")
    assert TRIALS == 50_000 and expected > ROWS >= rows
    bad = rate/(1-fraction)**2
    linear = rows*rate*(categories*u).sqrt()/(fraction*(1-fraction))
    quadratic = rows*(rows-1)*categories*rate*u/fraction**2
    exhaustion = (-(expected-rows)**2/(2*expected)).exp()
    return bad + linear + quadratic + exhaustion


def certification_loss():
    """Charge all raw positions, including a composite passing the single-factor test."""
    two = arb(2)
    alpha = arb("0.85")
    bad = discrepancy(alpha) + step_distribution(alpha)
    assert bad < two**-38
    raw = TRIALS*T
    assert raw == 250_000_000 and BITS == 512
    witness = raw*arb(9)/8*(two**(-N) + LEAVES*two**-511)
    composite = raw*((1+HEIGHT*two.log()/2)*two**-511 + two**(HEIGHT//2-511-MIN_W))
    assert HEIGHT % 2 == 0 and witness < two**-465 and composite < two**-456
    assert bad + witness + composite < two**-37
    print("Sampler, witness and composite pass bounds", bad, witness, composite)
    return two**-37


def campaign():
    mean, upper, factorial = moments()
    loss = certification_loss()
    assert spectrum() < arb("5.937e-11")
    hit = mean-factorial/2
    one = mean-factorial
    others = ROWS-1
    zero_lower = (1-upper)**others
    one_lower = others*one*(1-upper)**(others-1)
    two_upper = (others*factorial + others*(others-1)*upper**2)/2
    assert two_upper < zero_lower and two_upper < 2*one_lower
    prefix = 1-(1-hit)**ANY_ROWS-loss
    locator = ROWS*hit*(1-hit)**others + comb(ROWS, 2)*one**2*(1-hit)**(others-1)-loss
    assert prefix > arb("0.50003703") and locator > arb("0.50004203")
    first = prefix-star_loss(ANY_ROWS, 1)
    both = locator-star_loss(ROWS, 3)
    assert first > arb("0.5000346186") and both > arb("0.5000341992")
    assert ANY_ROWS*T == 4_785_000 and COUNT == 5_490_000
    assert COUNT < PERIOD == 5_500_001 and PERIOD % 2 and PERIOD % 3
    print("Other-row bounds for zero, one and two", zero_lower, one_lower, two_upper)
    print("Independent prefix and locator bounds", prefix, locator)
    print("Capped prefix and locator bounds", first, both)
    # This checks the larger old rank set with the smaller old trial cutoff.
    separation()
    return first, both


def saved_cutoff():
    """Prove the first crossing using one primorial and 128-bit leading intervals."""
    started = process_time()
    q = saved_step()
    assert q.bit_length() == 110_852_886
    start = 153_390_000
    first = fmpz.primorial_ui(start)
    drop = first.bit_length()-128
    low = first >> drop
    high = low+1
    threshold = N-q.bit_length()
    assert high.bit_length()+drop <= threshold
    for y in range(start+1, LARGE_Y+1, 2):
        if not fmpz(y).is_prime():
            continue
        before = high
        low *= y
        high *= y
        if high.bit_length()+drop <= threshold:
            continue
        # The last product was below 2^threshold. The new product is at
        # least 2^(threshold+1) even before the discarded bits are restored.
        prior_bits = before.bit_length()+drop
        wheel_bits = low.bit_length()+drop
        assert prior_bits <= threshold and wheel_bits >= threshold+2
        assert low.bit_length() == high.bit_length()
        q_shift = q.bit_length()-128
        q_top = q >> q_shift
        assert (q_top*low).bit_length() == ((q_top+1)*high).bit_length()
        product_bits = (q_top*low).bit_length() + q_shift + drop
        assert (y, wheel_bits, product_bits) == (SAVED_Y, 221_339_945, 332_192_830)
        print("Saved q cutoff, prior bit upper, W bits, qW bits, CPU seconds",
              y, prior_bits, wheel_bits, product_bits, process_time()-started)
        return y
    raise AssertionError("No primorial crossing")


def control():
    """Exhaust all shifts, checking CRT recovery, short powers and primality."""
    factors = (29, 31)
    q = prod(factors)
    width, v, x = 4, 13, 2**19
    primes = (2, 3, 5, 7, 11)
    wheel = prod(primes)
    assert q*wheel//primes[-1] < x <= q*wheel
    assert (width+1)*q*wheel < q**3
    inverse = pow(q, -1, wheel)
    distribution = Counter()
    positions = negative = passes = primes_found = false_passes = 0
    for c in range(wheel):
        offset = (c+1) % v
        z = (v*c-offset) % wheel
        wrap, rem = divmod(v*c-z-offset, wheel)
        assert rem == 0 and -1 <= wrap < v
        roots = [(-z-v*inverse) % p for p in primes]
        residue = sum(r*(wheel//p)*pow(wheel//p, -1, p)
                      for p, r in zip(primes, roots, strict=True)) % wheel
        assert (-residue-v*inverse) % wheel == z
        accepted = all(offset % p != r for p, r in zip(primes, roots, strict=True))
        assert accepted == (gcd(1+q*c, wheel) == 1)
        labels = [1+q*(c+wheel*d) for d in range(1, width+1)]
        truth = [bool(fmpz(n).is_prime()) for n in labels]
        if not accepted:
            assert not any(truth)
            continue
        negative += wrap < 0
        distribution[sum(truth)] += 1
        modulus = prod(labels)
        unit = pow(2, q//factors[0], modulus)
        common = pow(unit, z, modulus)
        step = pow(unit, wheel, modulus)
        for d, (n, prime) in enumerate(zip(labels, truth, strict=True), 1):
            positions += 1
            primes_found += prime
            assert gcd(n, modulus//n) == 1
            h = v*d+wrap
            assert 0 < h < (width+1)*v
            value = common*pow(unit, offset, n)*pow(step, h, n) % n
            assert value == pow(2, v*(n-1)//factors[0], n)
            passed = pow(value, factors[0], n) == 1 and gcd(value-1, n) == 1
            passes += passed
            if passed and not prime:
                false_passes += 1
                assert (c, d, n) == (120, 1, 523*4177)
            assert prime == any(verify(n, factors, b) for b in range(2, 10))
    assert sum(distribution.values()) == 480 and positions == 1920 and negative > 0
    assert (primes_found, passes, false_passes) == (626, 607, 1)
    print("Control row counts, prime positions, base-two passes, false passes, negative wraps",
          sorted(distribution.items()), primes_found, passes, false_passes, negative)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    control()
    campaign()
    saved_cutoff()
