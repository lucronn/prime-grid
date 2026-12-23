"""Bound a common 64-bit denominator and a capped pool of random translations."""
from math import comb, gcd, lcm

from flint import arb, ctx, fmpz
import numpy as np

import grid_reciprocal_template as template
from grid_radial_walk_bounds import MAX_BITS, PRIME_BITS
from grid_reciprocal_wide import ANY_ROWS, LOWER, N, T, Y


ROWS = template.ROWS
TRIALS = 50_000


def spectrum():
    """Average squared Fourier magnitudes before taking the maximum over h."""
    two = arb(2)
    assert PRIME_BITS == 64 and Y < 2**63
    assert N+24-LOWER < MAX_BITS == 222_000_000
    low = 63*two.log()
    assert low > arb(8*10**9).log() and 1 - 96/(840*low) > arb("0.99")
    pool = arb("0.99")*two**63/(64*two.log())
    per_wrap = (MAX_BITS+64)/(63*pool)
    bound = per_wrap*(1+arb.pi()**2/4)
    assert pool > 205_835_124_482_279_363
    assert per_wrap < arb("1.712e-11") and bound < arb("5.937e-11")
    print("Prime pool lower, per-wrap upper, squared spectrum upper", pool, per_wrap, bound)
    return bound


def campaign():
    """Apply the capped sampler losses to the independent template bounds."""
    template.campaign()
    template.separation()
    assert (ANY_ROWS, ROWS, T) == (959, 1100, 5000)
    two = arb(2)
    c_max = arb("33.55")
    u = arb("0.000729")
    assert T*c_max*(1+two**-28)*(1+two**-492)/((N-1)*two.log()) < u
    assert spectrum() < arb("5.937e-11")
    r = arb("5.937e-11")*c_max
    fraction = arb("0.9")
    bad = r/(1-fraction)**2
    expected = TRIALS*fraction/c_max
    assert bad < arb("1.992e-7") and expected > 1341 > ROWS
    print("Bad acceptance probability upper, good expected acceptances lower", bad, expected)
    results = []
    for m, categories, baseline, target in (
        (ANY_ROWS, 1, "0.5001882777", "0.5001858584"),
        (ROWS, 3, "0.50008258255", "0.5000747429"),
    ):
        linear = m*r*(categories*u).sqrt()/(fraction*(1-fraction))
        remainder = m*(m-1)*categories*r*u/fraction**2
        exhaustion = (-(expected-m)**2/(2*expected)).exp()
        assert exhaustion < arb("3.759e-10")
        lower = arb(baseline) - bad - linear - remainder - exhaustion
        assert lower > arb(target)
        print("Rows, linear loss, quadratic loss, exhaustion, success lower",
              m, linear, remainder, exhaustion, lower)
        results.append(lower)
    return tuple(results)


def capped_success(counts, rows, tries):
    """Count raw offset sequences by accepted rows and prime ranks, saturating at 3."""
    states = {(0, 0): 1}
    for _ in range(tries):
        next_states = {}
        for (accepted, hits), ways in states.items():
            for category, size in enumerate(counts):
                if category == 4 or accepted == rows:
                    key = accepted, hits
                else:
                    key = accepted+1, min(3, hits+category)
                next_states[key] = next_states.get(key, 0) + ways*size
        states = next_states
    assert sum(states.values()) == sum(counts)**tries
    return sum(states.get((rows, hits), 0) for hits in (1, 2))


def control():
    """Check the conditional sampling law and Parseval on a complete small grid."""
    q, width = 101, 4
    wheel = 2*3*5*lcm(*range(1, width+1))
    assert wheel == 360 and 2*q*wheel < q**3
    # Outcomes 0, 1, 2, >=3, rejected.
    outcomes = np.full(wheel, 4, dtype=np.int64)
    for c in range(wheel):
        if gcd(1+q*c, wheel) == 1:
            primes = sum(fmpz(1+q*(c+wheel//d)).is_prime() for d in range(1, width+1))
            outcomes[c] = min(3, primes)
    units = (outcomes != 4).astype(float)
    masks = [units]
    for j in (1, 2, 3):
        indicator = (outcomes == j).astype(float)
        assert indicator.sum() > 0
        masks.append(indicator - units*(indicator.sum()/units.sum()))
    masks = np.array(masks)
    centered = masks - masks.mean(axis=1, keepdims=True)
    variance = np.zeros(len(masks))
    spectrum_sum = np.zeros(wheel)
    rows, tries = 3, 8
    pool = (17, 19, 23, 29, 31)
    cases = 0
    for v in pool:
        inverse = pow(v, -1, wheel)
        taps = np.arange(v)*inverse % wheel
        averaging = np.zeros(wheel)
        averaging[taps] = 1/v
        power = abs(np.fft.fft(averaging))**2
        h = np.arange(wheel)
        h[h > wheel//2] -= wheel
        j = h*inverse % wheel
        j[j > wheel//2] -= wheel
        wraps = (v*j-h)//wheel
        assert np.array_equal(v*j, h+wheel*wraps)
        assert np.all(power <= 1/np.maximum(1, 2*abs(wraps)-1)**2 + 1e-14)
        spectrum_sum += power
        for z in range(wheel):
            shifts = ((z+np.arange(v))*inverse) % wheel
            variance += centered[:, shifts].mean(axis=1)**2
            counts = np.bincount(outcomes[shifts], minlength=5).tolist()
            zero, one, two, _, rejected = counts
            accepted = v-rejected
            assert accepted > 0
            full = sum(comb(tries, j)*accepted**j*rejected**(tries-j)
                       for j in range(rows, tries+1))
            event = (rows*(one+two)*zero**(rows-1)
                     + comb(rows, 2)*one**2*zero**(rows-2))
            raw = capped_success(counts, rows, tries)
            assert raw*accepted**rows == full*event
            cases += 1
    # FFT normalization is 1/W per coefficient, then square.
    predicted = abs(np.fft.fft(centered, axis=1)/wheel)**2 @ (spectrum_sum/len(pool))
    measured = variance/cases
    error = float(np.max(abs(predicted-measured)))
    assert cases == 1800 and error < 1e-14
    print("Toy category counts, exact cap checks, maximum Fourier error",
          np.bincount(outcomes).tolist(), cases, error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    control()
    campaign()
