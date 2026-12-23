"""Bound the prime fraction after a deep screen on a random certified progression."""
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_affine_root_mass import BITS, FAILURE, LEAVES, N, TWO, prime_windows
from grid_affine_weighted import fixed_modulus
from grid_select_fourier import reduced_grid
from grid_strip_holdout import small_primes


DEPTHS = (93_159_590, 93_159_591, 96_878_844, 96_878_845, 98_000_000, 110_600_000)
MINIMUM = 93_000_000


def errors():
    """Reuse the uniform prime estimate and bound the additional bilinear sum."""
    prime_windows()
    top = BITS*LEAVES
    assert N-top-2 == 221_243_944 and 3*(BITS-1)*LEAVES > N+1
    assert N*TWO.log() > 100_000_000*arb(10).log()
    assert (N+1)*TWO.log() < 100_000_001*arb(10).log()
    assert 4*MINIMUM > N+1 and 3*max(DEPTHS) < N
    assert fixed_modulus(MINIMUM) < TWO**-1000
    assert 2*((N+2)*TWO.log())**2 < TWO**135
    assert (N+3)**2 < 2**58 and top+1 < 2**27
    assert 4*(2+(N+2)*TWO.log()) < TWO**30
    # The previous large-sieve bound allows extra room for dyadic endpoints.
    alpha = arb("0.85")
    mean = TWO**(135+5+30+2+58+27)*(
        TWO**(-alpha*(BITS-1)) + 2*TWO**((1-alpha)*top-17_000_000)
        + TWO**((2-alpha)*top+1-arb(N)/2))
    assert mean < TWO**-177
    assert FAILURE + len(DEPTHS)*mean*TWO**86 < TWO**-70
    repeats = (N+1)*TWO.log()*(TWO**-MINIMUM+TWO**(top+1-N//2))
    assert repeats < TWO**-1000
    assert 16*(1+(N+1)*TWO.log())*TWO**-1000 < TWO**-950
    assert 4*(TWO**-86+TWO**-950+2*TWO**-110) < TWO**-80
    print("Mean bilinear error, full bad-step risk below", mean.str(12),
          (FAILURE + len(DEPTHS)*mean*TWO**86).str(12))


def harmonic(v):
    """Integral for d with at most two prime factors, plus a second evaluation."""
    z = v-2
    assert 0 < z < arb("0.6")
    c = integral = arb(0)
    for j in range(1, 201):
        c = (1/arb(j)+c)/2
        integral += (-1)**(j+1)*c*z**(j+1)/(j+1)
    error = z**202/(1-z)
    alternate = (v.log()**2 - TWO.log()**2)/2 + (1/v).polylog(2) - (1/TWO).polylog(2)
    assert error < TWO**-140 and abs(alternate-integral) < error+TWO**-165
    return 1+v.log()+alternate


def thresholds():
    results = {}
    raw_low = 2*(1-TWO**-48)/((N+1)*TWO.log())
    raw_high = 2*(1+TWO**-48)/(N*TWO.log())
    assert raw_low > TWO**-27
    for b in DEPTHS:
        low = harmonic(arb(N)/b-1)-TWO**-70
        high = harmonic(arb(N+1)/b-1)+TWO**-70
        # Include bad steps and a failed proof base on the lower side.
        lower = 1/high-TWO**-60
        upper = 1/low+TWO**-60
        results[b] = lower, upper
        print("Screen bits, verified lower, ideal upper", b, lower.str(16), upper.str(16))
        if b == 98_000_000:
            keep_low, keep_high = raw_low*low, raw_high*high
            # The first survivor among independent draws has the conditional law.
            print("Uniform raw proposals per survivor, lower and upper",
                  (1/keep_high).str(13), (1/keep_low).str(13))
            cap = 183_000_000
            guaranteed = (1-(-cap*keep_low).exp())*lower-TWO**-60
            assert guaranteed > arb("0.5")
            print("Raw draw cap, success above, annual seconds per raw draw",
                  cap, guaranteed.str(12), 365*86400/cap)
            extra = (2*raw_low-keep_high)
            assert extra > 0
            print("Extra allowed false positives per raw draw below this rate",
                  extra.str(12))
    for crossing, target in ((93_159_591, arb("0.5")), (96_878_845, arb("0.52"))):
        assert results[crossing-1][1] < target < results[crossing][0]
    assert results[98_000_000][0]-arb("0.02") > arb("0.505981")
    assert results[110_600_000][0] > arb("0.58999675")


def reduced():
    """Count prime logs on an ordinary progression, checking all screening cutoffs."""
    labels, step, primes = reduced_grid()
    assert int(labels[-1]) == 63_012_709 and step == 1798
    # A screened composite has every prime divisor at most max(n)/128.
    power_count = np.zeros(len(labels), dtype=np.uint8)
    distinct = np.zeros_like(power_count)
    prime_logs = np.zeros(len(labels))
    limit = int(labels[-1])
    kept = np.ones(len(labels), dtype=bool)
    screens = {}
    for p in small_primes(limit//128):
        if step % p == 0:
            continue
        power = p
        while power <= limit:
            offset = -int(labels[0])*pow(step, -1, power) % power
            if power == p:
                kept[offset::power] = False
                distinct[offset::power] += 1
            if offset < len(labels):
                power_count[offset::power] += 1
                prime_logs[offset::power] += np.log(p)
            power *= p
        if p <= 1024:
            screens[p.bit_length()] = kept.copy()
    assert np.array_equal(kept, primes)
    power_count[primes] = 1
    distinct[primes] = 1
    prime_logs[primes] = np.log(labels[primes])
    expected = {7: [1987, 1881, 118], 8: [1987, 1525, 11],
                9: [1987, 1153, 0], 10: [1987, 846, 0]}
    for b, target in expected.items():
        mask = screens[b]
        wheel = prod(small_primes(1 << b))
        assert np.array_equal(mask, [gcd(n, wheel) == 1 for n in labels.tolist()])
        assert np.max(abs(np.log(labels[mask])-prime_logs[mask])) < 1e-12
        counts = np.bincount(power_count[mask], minlength=4)[1:].tolist()
        assert counts == target
        repeats = mask & (distinct < power_count)
        print("Bits, survivors, counts by multiplicity, repeats", b,
              int(mask.sum()), counts, int(repeats.sum()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    errors()
    thresholds()
    reduced()
    print("CPU seconds", process_time()-start)
