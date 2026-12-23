"""Check the sampling, detection and height bounds for the shared multinomials."""
from fractions import Fraction
from random import Random

from flint import arb, ctx, fmpz

from grid_radial_common_budget import WIDTH, capacity
from grid_radial_common_density import BATCHES, N, STEP_BITS
from grid_radial_multinomial import random_width, valuation
from grid_strip_holdout import small_primes
from proth_interval_budget import mertens

HEIGHT = N+44
COUNT = BATCHES*WIDTH
L = 1 << 80


def coverage():
    two = arb(2)
    assert COUNT < 2**26 and HEIGHT < 2**29
    # Rosser and Schoenfeld lower and upper bounds for pi at the two endpoints.
    assert (two/385-arb("1.25506")/384)/two.log() > two**-9
    assert N-81 > 385 and 2*(N-81) > HEIGHT
    assert 10+(4*L+2)*arb(L)*two**-384 < 11
    bad_prime = 5*L**2*two**(29-375)
    bound = COUNT*arb(HEIGHT)/16*(15*two**-80+bad_prime)
    assert bad_prime < two**-183 and bound < two**-26
    assert bound/COUNT < two**-51
    print("Bad modulus per divisor, any missed composite, one position",
          bad_prime, bound, bound/COUNT)
    return bound


def detection(mask_loss):
    two = arb(2)
    bits = 2*HEIGHT
    tenth = arb("0.1")
    entropy = -(tenth*tenth.log()+(1-tenth)*(1-tenth).log())/two.log()
    log_exception = 1+bits*entropy+26+1+452-N
    assert log_exception < -20_000_000
    bias = (1-tenth*(1-1/two.sqrt()))**1024
    assert bias < two**-43
    phase_loss = two**-16+2*(1-two**-16)*(two**-29+bias)
    assert (2**29-1)*(two**-31+two**-62) < arb("0.25")
    assert 2**(64-32-26) > 2*27
    print("Entropy exception log2, character bound and phase loss",
          log_exception, bias, phase_loss)
    # The scale sum and the ordered-pair bound are checked in grid_radial_common_density.py.
    average = 2*arb("3587255.404")/((N-STEP_BITS-2)*two.log())*(1+two**-500)
    pairs = BATCHES*arb("0.005761")+BATCHES*(BATCHES-1)*average**2
    assert pairs < arb("8.62")
    bad_hash = pairs/128**2
    success = arb("0.50285711401")-bad_hash-phase_loss-mask_loss-two**-500
    assert success > arb("0.50231579")
    random_bits = 385*2+1024*(1+bits.bit_length())+2*(7*26+128*16)
    print("Mean upper, pairs upper, hash loss, success lower, stored random bits",
          average*BATCHES,pairs,bad_hash,success,random_bits)
    assert random_bits == 36974


def circuit_bound():
    """Lower bounds for an integer evaluated by a fixed arithmetic program."""
    two = arb(2)
    rough_bits = 10_000_000
    deviation_bits = rough_bits+1000
    # Maximal discrepancy for all reduced classes, using the original Vaughan estimate.
    assert 452+36+12+30+6*28+2-HEIGHT//24 < -deviation_bits-2000
    assert 36+28-arb("0.65")*HEIGHT < -deviation_bits-2000
    assert 2*(44+rough_bits+4) < N and rough_bits < STEP_BITS
    assert 2*two**(44+rough_bits-deviation_bits)/255 < two**-950
    assert two**-STEP_BITS+two**(2-N+STEP_BITS) < two**(-rough_bits-1000)
    assert arb(257)/255*4/(160*(N-rough_bits-1)*two.log())+two**-940 < two**-30
    base = 2*(1-two**-30)/(HEIGHT*two.log())
    assert base > two**-27
    rough_mass = rough_bits*two.log()/mertens(2**40,1)-1
    hits = base*rough_mass
    assert hits > arb("0.00121886")
    ratio = (hits-two**-27)*(1-two**-1000)*255/4*(N-rough_bits)/(N+101)
    assert two**-4 < ratio < two**-3 and N-STEP_BITS-3 == 221_461_055
    print("Prime probability, rough sum, composite probability, gate ratio and minimum",
          base,rough_mass,hits,ratio,N-STEP_BITS-3)
    assert fmpz(65537).is_prime()
    # For an integer fixed before the q draw, any p on the fixed 65537 branch
    # is reached at most twice over the possible steps.
    lower = (base/65537-two**-49-two**-1000)*(N-17)*two**-453
    assert lower > two**-468
    print("Universal log2 size as a fraction of X",lower)
    assert capacity(N-32) == capacity(N-500) == 731
    assert 731*arb("1.459571e-6")+two**-108 < arb("0.00107")


def circuit_examples():
    """Specialization at -1/(2q) preserves the reductions at every prime divisor."""
    checks = forced = 0
    for q in (23,37,53,101):
        samples = []
        for k in range(q,5*q):
            for p,e in fmpz(1+2*q*k).factor():
                if p > 2*q:
                    samples.append((k,int(p)))
        # Include the universal-zero branch as well as a polynomial selected
        # to catch exactly a prescribed subset of the large prime divisors.
        for rule in (lambda k: 1+2*q*k, lambda k: (k**3+7*k-1)**3,
                     lambda k: (k-samples[0][0])*(k-samples[-1][0])):
            specialized = rule(Fraction(-1,2*q))
            for k,p in samples:
                value = specialized.numerator*pow(specialized.denominator,-1,p)%p
                assert rule(k)%p == value
                checks += 1
                forced += int(specialized != 0 and value == 0)
    assert forced > 0
    print("Circuit reductions, zeros with nonzero numerator",checks,forced)


def width_trials():
    """Enumerate the short sampling grid and test both alternatives in the proof."""
    ell = 4099
    assert fmpz(ell).is_prime()
    counts = [0,0,0]
    missed = 0
    rng = Random(3301)
    for blocks in (8, 32):
        for base in (1 << 12, 1 << 18):
            low = 2*blocks*base
            for r in rng.sample(list(small_primes(3000)), 26):
                e = 1 + int(r*r < low)
                if r*e <= blocks:
                    continue
                j = base//r
                if j < 4*blocks:
                    branch = 0
                else:
                    mod = r*ell
                    delta, step = min((min((h*base)%mod, (-h*base)%mod), h)
                                      for h in range(1,blocks+1))
                    assert delta*blocks <= mod
                    if delta < blocks*r:
                        branch = 1
                        assert any((step*j+offset)%ell == 0
                                   for offset in range(-2*blocks,2*blocks+1))
                    else:
                        branch = 2
                        assert 2*(ell//step)*delta >= mod
                counts[branch] += 1
                total = 0
                for t in range(ell):
                    z = random_width(low,blocks,ell,t)
                    if valuation(blocks,z,r) >= e:
                        continue
                    assert (z%r)*blocks < e*r
                    assert (base*(ell+t)%(ell*r))*blocks < 2*e*r*ell
                    total += 1
                if branch != 1:
                    assert total*blocks <= 15*e*ell
                missed += total
    assert all(counts) and missed
    print("Short-seed trials by branch, all misses including exceptions",counts,missed)


def spectral_trials():
    """Check the transition test and the finite Fourier estimate on small primes."""
    tests = 0
    for p in small_primes(80):
        if p < 5:
            continue
        bits = 2*p.bit_length()
        # One sparse summand is 0 half the time, otherwise a random binary shift.
        for a in range(1,p):
            phases = [a*pow(2,j,p)%p for j in range(bits)]
            transitions = sum(p < 4*v < 3*p for v in phases)
            word = (a << (bits+1))//p
            assert transitions == ((word^(word>>1)) % (1 << bits)).bit_count()
            tests += 1
        periods = [pow(2,j,p) for j in range(bits)]
        distribution = [1]+[0]*(p-1)
        for _ in range(5):
            distribution = [bits*distribution[v]+sum(distribution[(v-r)%p] for r in periods)
                            for v in range(p)]
        assert sum(distribution) == (2*bits)**5
        for freq in range(1,p):
            c = sum(1+(2*arb.pi()*freq*r/p).cos() for r in periods)/(2*bits)
            s = sum((2*arb.pi()*freq*r/p).sin() for r in periods)/(2*bits)
            empirical = sum(n*(2*arb.pi()*freq*j/p).cos() for j,n in enumerate(distribution))
            assert (empirical/(2*bits)**5-(c**5-10*c**3*s**2+5*c*s**4)).contains(0)
    print("Binary-transition and exact convolution comparisons",tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    detection(coverage())
    circuit_bound()
    circuit_examples()
    width_trials()
    spectral_trials()
