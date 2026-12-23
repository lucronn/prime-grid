"""Interval and finite checks for the cost of sampling a low-order root with its label."""
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, N, W, TWO
from grid_radial_seed_bounds import step_distribution
from grid_strip_holdout import small_primes


DIVISOR_BITS = 76_000_000
MIN_HEIGHT = N - DIVISOR_BITS
DEGREE = 128
WHEEL = DEGREE*W
FAILURE = TWO**-74


def prime_windows():
    """Bound all endpoint errors over all dyadic sizes and reduced residue classes."""
    alpha = arb("0.85")
    duplicates = step_distribution(alpha)
    assert N == 332_192_810 and BITS == 512 and LEAVES == 216_697
    assert WHEEL == 1_241_560_320 and WHEEL < 2**31
    log_two = TWO.log()
    log_min = MIN_HEIGHT*log_two
    log_max = (N+2)*log_two
    assert 2+log_max < TWO**28 and DIVISOR_BITS+1 < 2**27
    assert DIVISOR_BITS < MIN_HEIGHT

    # BMOR at the fixed wheel. Its quadratic conductors divide 4W.
    r = arb("9.645908801")
    assert log_min > 500*arb(10).log() and log_min > 4*r*arb(WHEEL).log()**2
    t = (log_min/r).sqrt()
    ordinary = arb("1.4579")*WHEEL*t*(-t).exp()
    powers = arb("1.001")*WHEEL*(-log_min/2).exp()
    conductor = arb(4*W)
    exceptional = arb("1.012")*(-40*log_min/(conductor.sqrt()*conductor.log()**2)).exp()
    wheel_error = ordinary+powers+exceptional
    assert wheel_error < TWO**-128
    print("Wheel relative error, log2", (wheel_error.log()/log_two).str(10))

    # Primitive conductors d*e, d|q and e|WHEEL. The Gauss-sum bound
    # replaces J^3 by J^(5/2) in the short terms of Vaughan's identity.
    top = BITS*LEAVES
    max_scale = top+32
    cutoff = arb("0.132")
    assert top < 2**27 and max_scale+1 < MIN_HEIGHT
    exponents = (arb("2.5")*max_scale-alpha*top+(2*cutoff-1)*MIN_HEIGHT,
                 -alpha*(BITS-1),
                 max_scale-alpha*top-cutoff*MIN_HEIGHT/2,
                 2*max_scale-alpha*top-MIN_HEIGHT/2)
    print("Four log2 bounds", *(e.str(13) for e in exponents))
    boxes = TWO**(27+5+1)
    discrepancy = TWO**(12+6*28)*boxes*sum(TWO**e for e in exponents)
    discrepancy += TWO**(top+31+28-MIN_HEIGHT)
    bad = duplicates+(DIVISOR_BITS+1)*TWO**120*discrepancy
    print("Mean discrepancy and bad-step risk, log2",
          (discrepancy.log()/log_two).str(10), (bad.log()/log_two).str(10))
    assert discrepancy < TWO**-221 and bad < FAILURE

    # Each of two endpoints is <= 3H while the interval length is >= H/2.
    error = 4*TWO**-120+12*wheel_error
    ratio = (1-error)/(1+error)*N/(N+2)
    assert error < TWO**-115 and ratio > 1-TWO**-26
    assert DEGREE*LEAVES*BITS*log_two*TWO**(1-BITS) < TWO**-470


def mass_bound(screen_bits, weight):
    """Ratio of total proposal mass to prime mass, rounded down analytically."""
    bits = max(33, screen_bits)
    assert 1 <= weight <= DEGREE and 2**33 > 8_000_000_000
    low = bits*TWO.log()
    high = DIVISOR_BITS*TWO.log()
    theta = arb(DEGREE)/840*((high/low).log()+2/low)
    repeated = DEGREE**2*(low+1)*TWO**-bits
    constant = low+theta+repeated+TWO**-470
    assert high > constant
    alpha = arb(weight)/DEGREE
    return (1-TWO**-26)*((high+alpha*constant)/((1+alpha)*constant))**alpha


def proposals():
    print("Screen bits, weight, mass lower, 14-draw probability upper, median lower")
    for bits, weight, minimum in (
            (22, 128, 726813), (46, 128, 535779), (76, 128, 333221),
            (256, 128, 101787), (4096, 128, 6428), (1_000_000, 128, 27),
            (1_881_000, 128, 15), (22, 28, 16), (76, 64, 555),
            (76, 32, 21), (76, 29, 15)):
        mass = mass_bound(bits, weight)
        miss = 1-1/mass
        chance = 1-miss**14+FAILURE
        assert chance < arb("0.5") and 1-miss**(minimum-1)+FAILURE < arb("0.5")
        assert 1-miss**minimum > arb("0.5")
        print(bits, weight, mass.str(11), chance.str(11), minimum)


def partial_deduplication():
    """An upper sieve for the weighted composite total on the entire interval."""
    # K>2^221243915. Leave 2048 bits for the weighted remainder and
    # two for rounding down each dyadic Selberg level.
    k_bits = N-BITS*LEAVES-WHEEL.bit_length()
    budget = k_bits-2050
    high = (N+2)//2
    assert k_bits == 221_243_915 and high < budget
    print("Screen bits, weight, single-draw lower, 14-draw lower, draws sufficient")
    for bits in (22, 76):
        begin = max(bits, 33)
        log_two = TWO.log()
        delta = (arb(high)/begin).log()
        # Sum 1/p and log2(p)/p over unscreened split primes through 2^high.
        a = begin*log_two
        mass = delta/DEGREE+(1/a+2/a**2)/840
        moment = arb(high-begin)/DEGREE+(delta+2/a)/(840*log_two)
        if bits < 33:
            extra = arb(4)/256*(1/((bits-8)*log_two)+(arb(25)/(bits-8)).log())
            mass += extra
            moment += 33*extra
        inflation = (mass+arb(1)/(2**bits-1)).exp()
        for c, target in ((1, 1), (3, 2), (6, 13 if bits == 22 else 10)):
            weight = max(arb(c), arb(c*c)/3)
            envelope = (weight*mass).exp()
            harmonic = envelope-1+weight*moment*envelope/(budget-high)
            ratio = 2*(N+2)*inflation*harmonic/budget
            ratio += (N+2)*log_two*envelope*TWO**-2048
            ratio /= 1-TWO**-115
            hit = 1/(1+ratio)
            # Include the exceptional draws of q and final certificate base losses.
            loss = FAILURE+14*LEAVES*TWO**-511
            assert 1-(1-hit)**target-loss > arb("0.5")
            print(bits, c, (hit-loss).str(10), (1-(1-hit)**14-loss).str(10), target)


def squarefree_products(primes, limit, weight):
    """Each factor is visited once. The previous list excludes the new factor."""
    terms = [(1, 1)]
    for prime in primes:
        terms += [(d*prime, w*weight) for d, w in terms if d <= limit//prime]
    return terms


def finite_case(m, q, bits, trial_bits):
    """Compare the dP subfamily to every marked label on a reduced progression."""
    x = 1 << bits
    step = 3*m*q
    offset = 1+m*q*pow(m*q, -1, 3)
    length = (x+step-1)//step
    start = offset+step*length
    labels = start+step*np.arange(length, dtype=np.int64)
    assert fmpz(q).is_prime() and x < start < labels[-1] < 3*x < q**3
    trial = 1 << trial_bits
    degree = m//2
    limit = 1 << ((bits-1)//2)
    assert limit**2 < x and trial < limit
    primes = list(small_primes(isqrt(int(labels[-1]))))
    allowed = [p for p in primes if trial < p <= limit and p % m == 1 and gcd(p, step) == 1]

    # First count marked labels by crossing out forbidden classes. Every
    # surviving residue above one after the small primes is a single prime.
    eligible = np.ones(length, dtype=bool)
    remainder = labels.copy()
    distinct = np.zeros(length, dtype=np.int64)
    for p in primes:
        if step % p == 0:
            continue
        first = -start*pow(step, -1, p) % p
        if p <= trial or p % m != 1:
            eligible[first::p] = False
            continue
        distinct[first::p] += 1
        power = p
        while power <= labels[-1]:
            index = -start*pow(step, -1, power) % power
            remainder[index::power] //= p
            power *= p
    assert np.all(remainder[eligible] % m == 1)
    distinct += remainder > 1
    assert distinct[eligible].min() >= 1
    masses = np.zeros(length, dtype=np.int64)
    masses[eligible] = degree**(distinct[eligible]-1)
    prime = np.fromiter((fmpz(int(n)).is_prime() for n in labels), dtype=bool, count=length)
    assert np.all(masses[prime] == 1)

    # Count dP from scratch. Check exact weights and distinctness, including
    # d=1, with FLINT proof of primality of the large prime in each term.
    partial = np.zeros(length, dtype=np.int64)
    for d, weight in squarefree_products(allowed, limit, degree):
        first = -start*pow(step, -1, d) % d
        for index in range(first, length, d):
            large, residual = divmod(int(labels[index]), d)
            assert residual == 0 and large > limit
            if fmpz(large).is_prime():
                assert not partial[index] and masses[index] == weight
                partial[index] = weight
                assert (d == 1) == prime[index]
    assert np.all(partial[prime] == 1) and np.all(partial <= masses)
    print("Reduced m, trial bits, labels, primes, marked, dP weight, all weight",
          m, trial_bits, length, prime.sum(), eligible.sum(), partial.sum(), masses.sum())


def finite_checks():
    # Directly enumerate small roots to check multiplicities and prime powers.
    count = 0
    for m in (8, 16, 256):
        for n in range(1+m, 4097, m):
            roots = sum(pow(x, m//2, n) == n-1 for x in range(n))
            divisors = [p for p in small_primes(n) if n % p == 0]
            expected = (m//2)**len(divisors) if all(p % m == 1 for p in divisors) else 0
            assert roots == expected
            count += 1
    print("Direct root counts", count)
    for trial_bits in (0, 5, 9):
        finite_case(8, 769, 27, trial_bits)
    for trial_bits in (0, 10, 16):
        finite_case(256, 12289, 39, trial_bits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    prime_windows()
    proposals()
    partial_deduplication()
    finite_checks()
    print("CPU seconds", round(process_time()-started, 3))
