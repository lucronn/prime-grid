"""Check a coherent grid sampler on small complete progressions and price its registers."""
from fractions import Fraction
from math import gcd, isclose, log, prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_strip_holdout import small_primes

N = 332_192_810
PRIMES = tuple(small_primes(63))
CUTOFF = 31


def reduced_grid():
    factors = (29, 31)
    step = 2*prod(factors)
    x = 1 << 25
    first = 1+step*(x//step+1)
    count = 1 << (((2*x-first)//step+1).bit_length()-1)
    labels = first+step*np.arange(count)
    assert x < labels[0] <= labels[-1] <= 2*x < prod(factors)**3
    primes = np.array([fmpz(int(n)).is_prime() for n in labels], dtype=bool)
    # On these small inputs, try enough bases to certify every prime separately.
    certified = np.array([any(verify(int(n), factors, a) for a in range(2, 17))
                          for n in labels], dtype=bool)
    assert np.array_equal(primes, certified)
    print("Grid, prime count, raw rate", first, step, count, primes.sum(), primes.mean())
    return labels, step, primes


def coefficients(bits, step, labels):
    """Explicit sign table through 63. Build the independent real-space reference."""
    assert 1 <= bits <= 6
    pairs = []
    direct = np.zeros(len(labels))
    mass = norm = prep = 0.0
    for d in range(1, 1 << bits):
        if gcd(d, step) != 1:
            continue
        factors = [p for p in PRIMES if d % p == 0]
        if prod(factors) != d:
            continue
        sign = (-1)**len(factors)
        weight = prod(p/(p-1) for p in factors if p <= CUTOFF)/d
        shell = 1 << (d.bit_length()-1)
        rotate = shell*weight/4
        assert 0 < rotate <= 1
        for a in range(d):
            if gcd(a, d) == 1:
                pairs.append((a, d, sign*weight))
                norm += weight**2
                prep += rotate**2/(2*bits*shell**2)
        mass += weight
        # For squarefree d, mu(d) c_d(n) = product of (1-p) over shared primes.
        terms = np.full(len(labels), weight)
        for p in factors:
            terms[labels % p == 0] *= 1-p
        direct += terms
    assert isclose(prep, norm/(32*bits))
    return pairs, norm, direct/sqrt(norm), mass**2/norm, prep


def probability(waves, mask):
    return np.sum(np.abs(waves.ravel()[mask])**2)/len(waves)


def screened_rate(labels, primes, limit):
    eligible = np.ones(labels.size, dtype=bool)
    for p in PRIMES:
        if p <= limit:
            eligible &= labels % p != 0
    assert eligible[primes].all()
    return int(eligible.sum()), primes[eligible].mean()


def simulate(labels, step, primes, bits, width):
    """Each row represents a fresh classical block choice with equal probability."""
    size = 1 << width
    limit = (1 << bits)-1
    pairs, norm, direct, gain, prep = coefficients(bits, step, labels)
    bases = labels[::size]
    bins = np.arange(size)
    assert size > limit**2 and len(labels) % size == 0
    shape = len(bases), size
    full = np.zeros(shape, complex)
    near = np.zeros(shape, complex)
    unsigned = np.zeros(shape, complex)
    rounded = np.zeros(shape, complex)
    occupied = np.zeros(size, dtype=bool)
    row_sum = np.zeros(size)
    col_max = retained = 0.0
    for a, d, weight in pairs:
        numerator = step*a % d
        wave = np.exp(2j*np.pi*((bins*numerator) % d)/d)
        kernel = np.fft.fft(wave)/size
        phase = np.exp(2j*np.pi*((bases*a) % d)/d)*weight/sqrt(norm)
        full += phase[:, None]*kernel
        distance = np.abs(bins*d-numerator*size)
        distance = np.minimum(distance, size*d-distance)
        keep = 2*limit**2*distance < size*d
        assert keep.any() and not occupied[keep].any()
        occupied |= keep
        for j in np.flatnonzero(keep):
            recovered = Fraction(int(j), size).limit_denominator(limit) % 1
            assert recovered.denominator == d
            assert recovered.numerator*pow(step, -1, d) % d == a
        tail = np.abs(kernel)
        tail[keep] = 0
        row_sum += tail
        col_max = max(col_max, tail.sum())
        retained += weight**2/norm*np.sum(np.abs(kernel[keep])**2)
        near[:, keep] = phase[:, None]*kernel[keep]
        unsigned[:, keep] = np.sign(weight)*near[:, keep]
        rounded[:, distance.argmin()] = phase

    exact, kept, positive, snapped = [
        np.fft.ifft(data, axis=1, norm="ortho") for data in (full, near, unsigned, rounded)
    ]
    assert np.max(np.abs(exact.ravel()*sqrt(size)-direct)) < 1e-10
    ideal = probability(exact, primes)
    assert isclose(ideal, gain*primes.mean(), abs_tol=1e-12)
    assert isclose(probability(kept, slice(None)), retained, abs_tol=1e-12)
    assert isclose(probability(snapped, slice(None)), 1, abs_tol=1e-12)
    error = sqrt(probability(kept-exact, slice(None)))
    schur = sqrt(row_sum.max()*col_max)
    assert error <= schur+1e-12
    assert schur <= sqrt(2)*(1+log(size))*limit/sqrt(size)
    actual = probability(kept, primes)
    assert abs(sqrt(actual)-sqrt(ideal)) <= error+1e-12
    print(bits, width, len(bases), len(pairs),
          *(f"{x:.9f}" for x in (prep, retained, ideal, actual, probability(positive, primes),
                                 probability(snapped, primes), error, schur)))


def support_limit():
    """Bound any mixture of complete denominator groups with one weight per group."""
    two = arb(2)
    ln2 = two.log()
    tail = (2/(arb(CUTOFF).sqrt()-1)).exp()
    for p in PRIMES:
        if 2 < p <= CUTOFF:
            tail *= 1+1/(p*(arb(p).sqrt()-1))
    constant = 1+2*tail
    assert constant < arb("7.473")
    print("Denominator sum additive constant", constant)
    # Exact finite control. A fixed number of groups is best spent on the
    # smallest totients. Allow all odd squarefree d up to 4095 for this check.
    totients = []
    for d in range(1, 4096, 2):
        if all(d % (p*p) for p in PRIMES):
            totients.append(int(fmpz(d).euler_phi()))
    total = arb(0)
    for count, phi in enumerate(sorted(totients), 1):
        total += arb(1)/phi
        assert total < constant+arb(count).log()/2
    print("Finite support sizes checked", len(totients))
    raw = 2*(1+two**-492)*(1+two**-48)/(N*ln2)

    def upper(log_count):
        gain = constant+log_count/2
        rate = ((gain*raw).sqrt()+two**-52)**2/(1-two**-132)
        # Grant complete success on a bad step or an abort.
        return 1-(1-two**-38)*(1-rate)**14

    assert upper(16_046_501*ln2) < arb("0.5") < upper(16_046_502*ln2)
    print("14 draws, one billion groups, upper bound", upper(arb(10**9).log()))
    for bits in (128, 16_000_000, 16_046_501):
        print("14 draws, group budget exponent, upper bound", bits, upper(bits*ln2))


def production():
    """Interval checks for a conditional sampler. No large candidate is allocated."""
    two = arb(2)
    ln2 = two.log()
    assert 100_000_000*arb(10).log() < N*ln2 < (N+1)*ln2 < 100_000_001*arb(10).log()
    assert 3*511*216_697 > N+44
    min_width = N-512*216_697-2
    assert 9*arb("0.05")/((N-1)*ln2)**2+6*two**-56 < two**-48
    assert prod(Fraction(p, p-1) for p in PRIMES if 2 < p <= CUTOFF) < 4
    reciprocal_tail = (arb.pi()**2/8)*prod(1-arb(1)/(p*p) for p in PRIMES if 2 < p <= CUTOFF)
    acceptance = (1-arb(1)/CUTOFF)*(1-two**-492)*ln2/(64*reciprocal_tail)
    prep_fail = (1-acceptance)**2048
    print("Tail product, preparation lower bound, failure cap", reciprocal_tail, acceptance, prep_fail)
    assert prep_fail < two**-30

    def chance(bits, draws):
        width = 2*bits+160
        assert width <= min_width
        error = two.sqrt()*(1+width*ln2)*two**-80
        assert error < two**-52
        ideal = (1-two**-48)*(1-two**-492)*bits/((N+1)*reciprocal_tail)
        rate = (ideal.sqrt()-error)**2*(1-prep_fail)*(1-two**-493)
        return rate, (1-two**-38)*(1-(1-rate)**draws)

    b = 110_600_000
    rate, combined = chance(b, 2)
    print("Example, one draw given good step, two draws overall", b, rate, combined)
    assert combined > arb("0.55")
    print("Draws, least b clearing this bound, transform width, d+a+k qubits, success floor")
    for draws in (2, 3, 5, 10, 14):
        lo, hi = 1, b
        while lo+1 < hi:
            mid = (lo+hi)//2
            if chance(mid, draws)[1] > arb("0.5"):
                hi = mid
            else:
                lo = mid
        assert chance(lo, draws)[1] < arb("0.5") < chance(hi, draws)[1]
        print(draws, hi, 2*hi+160, 4*hi+160, chance(hi, draws)[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    ctx.prec = 192
    labels, step, primes = reduced_grid()
    print("b w blocks tags prep retained ideal joint unsigned nearest error Schur")
    for b in (3, 4, 5, 6):
        print("Screen through", (1 << b)-1, "survivors, rate",
              *screened_rate(labels, primes, (1 << b)-1))
        for w in sorted({2*b, 2*b+2, 14}):
            simulate(labels, step, primes, b, w)
    production()
    support_limit()
    print("CPU seconds", round(process_time()-start, 3))
