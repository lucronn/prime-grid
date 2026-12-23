"""A one-to-one order-256 generator, direct screen, and finite bounds on prime yield."""
from hashlib import sha256
from math import factorial, isqrt, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, is_power, mpz, powmod, primorial

from grid_affine_depth import N, T4_YEAR_BYTES, TWO
from grid_affine_projection import LIMIT, SEED
from grid_reciprocal_density import tree_product
from grid_strip_holdout import small_primes


SHIFT = 1_297_629
WIDTH_BITS = 1_297_627
LEVEL = 646_000
MIN_COUNT_BITS = WIDTH_BITS-10
MAX_TRIAL_BITS = 14_600
EARLY_GAPS = {22: arb(16), 28: arb("20.2")}


def label_index_range(width_bits):
    """All u = 6j+1 in [322,324) times 2^(width_bits-8)."""
    left = 322 << (width_bits-8)
    right = 324 << (width_bits-8)
    return (left+4)//6, (right+4)//6


def parameters():
    assert N == 332_192_810 and LIMIT == 1 << 22
    assert 128*(SHIFT+WIDTH_BITS) == N-42
    power = 128*8+42
    assert 322**128 > 1 << power
    assert 324**128+1 < (3 << power)
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+2)*TWO.log() < 100_000_001*arb(10).log()
    assert WIDTH_BITS+1 < SHIFT
    lower, upper = label_index_range(WIDTH_BITS)
    assert upper-lower > (1 << MIN_COUNT_BITS)
    primes = [p for p in small_primes(LIMIT) if p % 256 == 1]
    assert len(primes) == 2298
    modulus = mpz(prod(primes))
    assert modulus.bit_length() == 46_962
    rate = prod(1-arb(128)/p for p in primes)
    mean = sum(arb(128)/p for p in primes)
    assert rate > arb("0.22") and mean < arb("1.27")
    assert modulus.bit_length()-MIN_COUNT_BITS < -1000
    print("Screen primes, period bits, complete period survival, mean strikes",
          len(primes), modulus.bit_length(), rate.str(14), mean.str(12))
    return lower, upper, modulus


def draw(rng, lower, upper, modulus):
    """Uniform rejection sampling without expanding any full label."""
    scale = powmod(2, SHIFT, modulus)
    tries = 0
    while True:
        tries += 1
        u = mpz(6*rng.randrange(lower, upper)+1)
        residue = 1+powmod(scale*(u % modulus), 128, modulus)
        if gcd(residue, modulus) == 1:
            return u, tries


def lift(parameters, extra_modulus):
    start = process_time()
    u, tries = draw(Random(SEED), *parameters)
    assert tries == 7 and not is_power(u)
    digest = sha256(int(u).to_bytes((u.bit_length()+7)//8, "little")).hexdigest()
    assert digest == "e80b530862cc1c19083a97b1f4f5c4c42b7733d109d8b070864234d840627b32"
    print("Draw count, CPU seconds, u digest", tries, round(process_time()-start, 4), digest)
    start = process_time()
    n = 1+((u**128) << (128*SHIFT))
    assert n.bit_length() in (N+1, N+2) and n % 12 == 5
    assert n.bit_scan1(1) == 128*SHIFT
    print("Full label bits, construction CPU seconds", n.bit_length(), round(process_time()-start, 4))
    start = process_time()
    assert gcd(n, primorial(LIMIT)) == 1
    print("All-prime screen independent gcd, CPU seconds", 1, round(process_time()-start, 4))
    start = process_time()
    assert gcd(1+powmod(u << SHIFT, 128, extra_modulus), extra_modulus) == 1
    assert gcd(n, extra_modulus) == 1
    print("Extended screen through 2^28, both checks passed, CPU seconds",
          round(process_time()-start, 4))


def split_sieve():
    """Exact mapped sieve from 2^22 to 2^33. All candidates exceed the strike primes."""
    flags = np.ones(1 << 25, dtype=bool)
    flags[:1 << 14] = False
    for p in small_primes(isqrt(1 << 33)):
        if p > 2:
            flags[-pow(256, -1, p) % p::p] = False
    assert flags.sum() == 3_072_001
    return flags


def extended_screen(flags):
    """Build the second screen and its exact survival fraction over a complete period."""
    primes = 256*np.flatnonzero(flags[:1 << 20])+1
    assert len(primes) == 112_099 and LIMIT < primes[0] < primes[-1] < 1 << 28
    modulus = tree_product(primes)
    survival = arb(tree_product(primes-128))/modulus
    print("Additional primes, ideal conditional survival", len(primes), survival.str(16))
    return mpz(int(modulus)), survival


def split_moments(flags, bits):
    """Use integer reciprocal floors throughout."""
    log_two = TWO.log()
    harmonic = arb(0)
    moment = arb(0)
    integral = arb(0)
    count = 0
    for a in range(bits, 33):
        # For t anywhere in this band charge the whole gap to its upper edge.
        assert (a+1)*log_two-moment < EARLY_GAPS[bits]
        width = 1 << (a-8)
        primes = 256*(np.flatnonzero(flags[width:2*width])+width)+1
        floors = int(((1 << 60)//primes).sum(dtype=np.int64))
        assert floors <= 1 << 52
        mass = 128*arb(floors)*TWO**-60
        count += len(primes)
        harmonic += mass
        # Concavity gives log2(p) >= a-1+p/2^a in this band.
        moment += ((a-1)*mass+128*len(primes)*TWO**-a)*log_two
        integral += (32-a)*mass*log_two
    assert harmonic+128*count*TWO**-60 < arb("0.406")
    print(f"Split primes (2^{bits}, 2^33], lower harmonic / log moment / integrated excess",
          count, harmonic.str(10), moment.str(10), integral.str(10))
    return harmonic, moment, integral


def sieve_bounds(flags, extra_survival):
    """Bound the prime fraction conditional on surviving each listed trial depth."""
    log_two = TWO.log()
    rounding = TWO**(2*LEVEL-MIN_COUNT_BITS)*(1+LEVEL*log_two)**254
    assert rounding < TWO**-840
    assert arb(2)**101/factorial(101) < TWO**-430
    assert arb(8)**66/factorial(66) < TWO**-110
    assert 66*(MAX_TRIAL_BITS+7)+7-MIN_COUNT_BITS < -1000
    assert (-arb(16)).exp() > TWO**-24
    assert arb("1.27")+arb("0.406") < 2
    lower = 33*log_two
    degree = arb(128)
    upper = MAX_TRIAL_BITS*log_two
    partial_error = degree/840*(1/lower+2/lower**2)
    assert arb("1.27")+arb("0.406")+(upper/lower).log()+partial_error < 8
    mean_extra = arb("1.27")*22*log_two+arb("0.406")*lower-lower
    assert mean_extra+degree/840*((upper/lower).log()+2/lower) < 7

    print("Bits, constant upper, retained small mass, reciprocal rate lower,",
          "14 guesses upper, guesses necessary")
    for bits, necessary in ((22, 10318), (28, 8119), (76, 3047), (256, 918),
                            (4096, 56), (8192, 27), (14600, 15)):
        if bits in EARLY_GAPS:
            level = LEVEL-100*bits
            retained = 1-TWO**-430
            begin = 33
            first_mass, credited, first_integral = split_moments(flags, bits)
            extra = first_integral+lower*first_mass
        else:
            level = LEVEL-6*bits
            begin = bits
            mu = 1+7/(bits*log_two)
            retained = 1-(6-mu-6*(6/mu).log()).exp()
            credited = arb(0)
            extra = arb(0)
        assert level > 2*begin
        start = begin*log_two
        end = level*log_two
        trial = bits*log_two
        repeat = 128**2*(trial*TWO**(-2*bits)+(trial+1)*TWO**(-bits-8))
        constant = start-credited+degree/840*((end/start).log()+2/start)+repeat
        assert constant > EARLY_GAPS.get(bits, 0)+repeat
        harmonic_error = degree/840*(1/start+2/start**2)
        area = start*(1+2*log_two-harmonic_error)+extra
        total = 2*area*(end+constant)/(2*start+constant)**2
        # The tiny finite-population correction also permits draws without replacement.
        chance = (1/(retained*total)+rounding*TWO**24)/(1-TWO**-80)
        chance *= 1+TWO**-100
        miss = 1-chance
        assert 1-miss**(necessary-1) < arb("0.5")
        assert 1-miss**necessary > arb("0.5")
        print(bits, constant.str(11), retained.str(11), (1/chance).str(12),
              (1-miss**14).str(12), necessary)
        if bits == 22:
            # Keep the same sieve estimate for the number of primes. Only V changes
            # in the survivor lower bound, by the exact product over the extra primes.
            transferred = chance/extra_survival
            assert 1-(1-transferred)**8103 < arb("0.5")
        if bits == 28:
            assert chance < transferred and 1-miss**731 < arb("0.060507")
            print("28 bits, reciprocal via 22-bit screen, direct 731 guesses upper",
                  (1/transferred).str(12), (1-miss**731).str(12))
    annual = 8*T4_YEAR_BYTES
    assert annual//(N*(N-2)) == 731
    print("Write years for 10,318 dense tests", (arb(10318*N*(N-2))/annual).str(10))
    print("Write years for 8,119 dense tests", (arb(8119*N*(N-2))/annual).str(10))


def reduced(degree, shift, width):
    """Check all reduced positions against a full primorial and a separate probable-prime test."""
    low, high = label_index_range(width)
    assert width+1 < shift
    trial = 1 << 16
    modulus = prod(p for p in small_primes(trial) if p % (2*degree) == 1)
    all_primes = primorial(trial)
    passed = primes = 0
    previous = 0
    for j in range(low, high):
        x = (6*j+1) << shift
        n = mpz(1+x**degree)
        assert n > previous and n % 12 == 5 and powmod(x, degree, n) == n-1
        previous = n
        hit = gcd(1+pow(x, degree, modulus), modulus) == 1
        assert hit == (gcd(n, all_primes) == 1)
        if hit:
            passed += 1
            approved = powmod(3, (n-1)//2, n) == n-1
            assert approved == bool(fmpz(int(n)).is_probable_prime())
            if approved:
                assert fmpz(int(n)).is_prime()
                primes += 1
    print("Reduced degree, labels, survivors, Proth certificates", degree, high-low, passed, primes)
    return passed, primes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    design = parameters()
    flags = split_sieve()
    extra_modulus, extra_survival = extended_screen(flags)
    sieve_bounds(flags, extra_survival)
    assert reduced(128, 18, 16) == (28, 1)
    assert reduced(16, 23, 21) == (1006, 45)
    lift(design, extra_modulus)
    print("CPU seconds", round(process_time()-started, 3))
