"""Locate the first isolated prime using one folded coefficient and a log-Gaussian."""

from hashlib import sha256
from math import ceil, comb, exp, factorial, isqrt, log, pi
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from proth_cm58wrapkernel import proth
from proth_cm58wraplogroot import BUCKET, EXPONENT, WIDE, prefix_counts, wide_mask
from proth_cm58wraplogtrace import unit_grid

PERIOD = 56
# Reciprocal width, last nonnegative Fourier mode, multiplier ratio in percent.
SCANS = ((21, 2304, 178), (64, 7040, 121))


def mobius_correction(m, size):
    """Process each small squarefree cofactor once across the whole progression."""
    mu = np.ones(size, dtype=np.int8)
    prime = bytearray([1])*size
    for p in range(2, size):
        if prime[p]:
            if p*p < size:
                prime[p*p::p] = bytes((size-1-p*p)//p+1)
                mu[p*p::p*p] = 0
            mu[p::p] *= -1
    mu[::2] = mu[::3] = 0
    corrections = np.zeros(size, dtype=np.int32)
    corrections[1:] = 1
    for d in np.flatnonzero(mu)[1:].tolist():
        pos = d + (-(2+pow(2, -m, d))*pow(3, -1, d)) % d
        corrections[pos::d] += mu[d]
    return corrections


def frequencies(m, last):
    """Compute only the 1+2Q coefficient, normalizing by D^s before returning."""
    q = 1 << m
    grid = unit_grid(q)
    assert grid[1, 0, 0] == 1+2*q
    amplitude = 1.0/grid.astype(float)**2
    amplitude[0, 0, 0] = 0.
    log_phase = (-2j*pi/PERIOD)*np.log(grid)
    output = np.empty(last+1, dtype=complex)
    block = max(1, min(256, 2**16//q))
    for a in range(0, len(output), block):
        h = np.arange(a, min(a+block, len(output)))
        data = amplitude*np.exp(h[:, None, None, None]*log_phase)
        transform = np.fft.fftn(data, axes=(1, 2, 3))
        logs = np.log1p(transform)
        entry = (logs[:, 0]-logs[:, 1]).sum(axis=(1, 2))/q
        output[h] = entry*(3*q)**2*np.exp((2j*pi/PERIOD*log(3*q))*h)
    return output


def evaluate(samples, m, corrections, steps):
    """Periodize the Gaussian by Poisson summation. Fold Fourier modes onto the scan grid."""
    bins = steps*PERIOD
    h = np.arange(len(samples))
    kernel = np.sqrt(2*pi)/bins * np.exp(-0.5*(2*pi*h/bins)**2)
    kernel[1:] *= 2
    folded = np.zeros(bins, dtype=complex)
    np.add.at(folded, h % bins, kernel*samples)
    grid = np.arange(-steps-1, ceil(steps*log(len(corrections)))+1)
    y = grid/steps
    raw = (np.fft.ifft(folded).real*bins)[grid % bins] * np.exp(2*y)
    corrected = raw.copy()
    logs = np.log(np.arange(len(corrections)) + (2 + 2.**(-m))/3)
    for i, u in enumerate(y):
        delta = u-logs
        corrected[i] += corrections @ np.exp(2*delta-0.5*(delta*steps)**2)
    return y, raw, corrected


def estimate(y, normalized, m, steps):
    crossing = np.flatnonzero(normalized[1:] >= .5)
    if not len(crossing):
        return None
    j = 1+crossing[0]
    if normalized[j-1] <= 0:
        return None
    sigma = 1/steps
    center = y[j]-sigma/2+sigma*(log(normalized[j]/normalized[j-1])-2*sigma)
    position = exp(center)-(2+2.**(-m))/3
    return round(position), position


def controls(steps, last):
    """Check each small empirical peak against FLINT and the entire unscreened family."""
    for m in (7, 9, 11):
        size = 1 << (m-2)
        start = process_time()
        c = mobius_correction(m, size)
        samples = frequencies(m, last)
        y, raw, corrected = evaluate(samples, m, c, steps)
        result = estimate(y, corrected, m, steps)
        elapsed = process_time()-start
        ns = [1+((2+3*i) << m) for i in range(size)]
        flags = np.array([bool(fmpz(n).is_prime()) for n in ns])
        timings = []
        for _ in range(9):
            before = process_time()
            for _ in range(200):
                first = next(i for i, n in enumerate(ns) if proth(n))
            timings.append((process_time()-before)/200)
        assert first == np.flatnonzero(flags)[0] == result[0]
        locations = np.log(np.array(ns)[flags]/(3 << m))
        wanted = np.zeros_like(y)
        for center in locations:
            wanted += np.exp(2*(y-center)-.5*((y-center)*steps)**2)
        interior = y < log(size)-12/steps
        difference = np.max(abs(corrected[interior]-wanted[interior]))
        print("m, labels, primes, first i, estimated i, uncorrected, max interior error",
              m, size, int(sum(flags)), first, result[1], estimate(y, raw, m, steps), difference)
        assert difference < 1e-4
        print("CPU ms scan vs first Proth success", elapsed*1000, median(timings)*1000)
        center = round(steps*locations[0])/steps
        sampling_control(m, steps, center, corrected[np.argmin(abs(y-center))])


def sampling_control(m, steps, center, measured):
    """Sample the ideal positive log series after Gaussian smoothing, with DC supplied."""
    q = 1 << m
    d = 3*q
    x = d*exp(center)
    cutoff = ceil(x*exp(16/steps))
    sieve = bytearray([1])*(cutoff+1)
    for p in range(2, isqrt(cutoff)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes(1+(cutoff-p*p)//p)
    weights = np.zeros(d)
    for p in range(5, cutoff+1):
        if not sieve[p]:
            continue
        power = p
        degree = 1
        while power <= cutoff:
            u = log(power/x)
            weights[power%d] += exp(-2*u-.5*(u*steps)**2)/degree
            power *= p
            degree += 1
    target = weights[1+2*q]
    assert abs(target-measured) < 1e-5
    transformed = np.fft.fftn(weights[unit_grid(q)]).real
    transformed[1] *= -1
    principal = transformed.flat[0]/q
    rest = transformed.ravel()[1:]*(q-1)/q
    assert abs(principal+rest.mean()-target) < 1e-10
    rng = np.random.default_rng(110031+m)
    draws = principal+rng.choice(rest, (4096, 32)).mean(axis=1)
    print("Ideal positive peak, RMS at 32 draws, empirical RMS, detections / 4096",
          target, rest.std()/np.sqrt(32), np.sqrt(np.mean((draws-target)**2)),
          np.count_nonzero(draws >= .5))


def sampling_bound(steps):
    """Real part of each character sample after removing the principal character."""
    sigma = arb(1)/steps
    minimum = EXPONENT*arb(2).log()
    maximum = minimum+arb(3*WIDE).log()
    # Integrated Gaussian upper/lower coefficients in units of sigma*X/log X.
    allowance = 50/(minimum*sigma) + arb(2)**-80
    mean = (2*arb.pi()).sqrt()*(sigma**2/2).exp()+allowance
    energy = arb.pi().sqrt()*(9*sigma**2/4).exp()-allowance
    assert mean < arb('2.52') and energy > arb('1.77')
    high = 3*WIDE*sigma*(-arb('11.5')*sigma).exp()/minimum
    low = 3*sigma*(-1-sigma).exp()/maximum
    assert low > arb(2)**-34 and high < arb('0.097')
    # Allow for the exact mean, the principal term and the (Q-1)/Q rescaling.
    assert energy/2-mean**2*high > arb('0.26')
    # The target is at most 8Z^2. Its squared mean is negligible relative to C.
    assert (8*WIDE**2+1)**2 < arb(2)**(EXPONENT-34)/1000
    print("Upper C/Q, lower C/Q, variance coefficient before mean subtraction",
          float(high), float(low), float(energy/2-mean**2*high))


def projected_mass(r, modulus):
    """Absolute projected Dirichlet norm, including the residue below the modulus."""
    zeta = r.zeta()
    alpha = zeta*(1-2**(-r))*(1-3**(-r))
    tail = (modulus-6)**(1-r)/(3*(r-1))
    assert alpha*tail < 1
    return (arb(3)/2)**r + zeta*(1 + alpha/(1-alpha*tail))


def certify(steps, last, ratio):
    """Bound the normalized scan error up to and including the first crossing."""
    r = arb(5)/4
    slow = arb(33)/32
    assert projected_mass(r, arb(384)) < 32
    assert projected_mass(slow, 3*arb(2)**EXPONENT) < 512
    assert projected_mass(arb(2), arb(384)) < 8
    sigma = arb(1)/steps
    top = arb(WIDE).log()
    assert top < 20 and (arb(ratio)/100).log() > 12*sigma
    shifted_mass = 40*(r*top).exp()
    competitor = shifted_mass*(-arb("11.5")**2/2).exp()
    # Positive-image repeats begin at distance PERIOD−1. All other images are remote.
    wrap = 1024*(slow*top+(slow-2)*(PERIOD-1)).exp()
    remote = 8*(2*top-1/(2*sigma**2)).exp()*40
    truncation = 80*(2*top-(2*arb.pi()*sigma*last/PERIOD)**2/2).exp()
    arithmetic = 4*arb(WIDE)**2*arb(2)**-100
    error = competitor + wrap + remote + truncation + arithmetic
    assert error < arb(2)**-37
    min_signal = (-arb("4.5")-6*sigma).exp()
    assert min_signal > arb("0.008")
    assert (-arb(2)-4*sigma).exp()+error < arb(1)/2
    assert (-arb(1)/8-sigma).exp()-error > arb(1)/2
    shift = 2*sigma*error/(min_signal-error)
    index_error = WIDE*(shift.exp()-1)
    assert index_error < arb("0.025")
    print("Steps, number of samples, character count ratio vs wide pass", steps,
          last+1, WIDE/(last+1))
    print("Competitors, periodic images, Fourier tail, numerical budget, total, index error",
          *(float(v) for v in (competitor, wrap, truncation, arithmetic, error, index_error)))


def supply():
    """Use the archived 28-bit density model before any additional exclusions."""
    raw = wide_mask(False)
    counts, clean = prefix_counts(raw)
    lo, hi = arb(149)/10**9, arb(151)/10**9
    for steps, _, ratio in SCANS:
        floor = arb(0)
        stop = 100*WIDE//(ratio*BUCKET)
        assert arb(ratio)/100 > (arb(12)/steps).exp()
        for b in range(1, stop+1):
            end = (b*ratio+99)//100
            other = counts[end]-1
            x = hi*other
            loss = x**12/factorial(12)
            for j in (2, 4, 6, 8, 10):
                loss += x**j*comb(j+1, 2)/(factorial(j)*(WIDE-j-2))
            floor += (clean[b]-clean[b-1])*lo*((1-hi)**other-loss)
        assert floor > arb(1)/2
        print("Ratio %, endpoint, clean, model floor", ratio, stop*BUCKET,
              clean[stop], floor.str(12))


def real_prefix():
    size = 1 << 18
    begin = process_time()
    c = mobius_correction(EXPONENT, size)
    end = process_time()
    direct = np.zeros(size, dtype=np.int32)
    for d in range(1, size, 2):
        if d % 3 == 0:
            continue
        weight = int(fmpz(d).moebius_mu())
        if not weight:
            continue
        power = pow(2, EXPONENT, d)
        i = d+(-(1+2*power)*pow(3*power, -1, d)) % d
        direct[i::d] += weight
    assert np.array_equal(direct, c)
    total = int(c @ np.arange(1, size+1, dtype=np.int64))
    print("Full-scale prefix, nonzero corrections, range, first moment, CPU",
          size, np.count_nonzero(c), c.min(), c.max(), total, end-begin)
    print("Correction SHA256", sha256(c.astype("<i4").tobytes()).hexdigest())


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    for steps, last, ratio in SCANS:
        certify(steps, last, ratio)
        sampling_bound(steps)
        controls(steps, last)
    real_prefix()
    supply()
