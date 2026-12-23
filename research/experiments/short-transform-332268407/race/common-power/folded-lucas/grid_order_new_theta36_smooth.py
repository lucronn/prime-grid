"""A radial Poisson approximation on the affine prime windows."""
from collections import Counter
from ctypes import CDLL, c_double
from itertools import combinations
from math import gcd, isqrt, pi, sqrt

from flint import arb, ctx, fmpz
import numpy as np

from grid_order_new_theta36_line import K_BITS, N, W
from grid_strip_holdout import small_primes


WIDTH = 320_000
WINDOWS = 124
CUTOFF = 1 << 24
MODES_BITS = 1_000_000
CELL_BITS = 27_000_000
CAP = 137_000
SCALE = 1 << 20


def prediction_bounds():
    """Fixed-point upper bounds use upward rounding at every prime."""
    small = []
    bits = variance = 0
    scale = 1 << 80
    product = survival = scale
    for p in small_primes(CUTOFF):
        product += (product+p-2)//(p-1)
        if p <= 19:
            continue
        bits += p.bit_length()
        if p <= 1501:
            small.append(p)
        else:
            variance += ((WIDTH-1)//p+1)**2
            survival -= survival//p
    assert bits == 24_678_239
    retained = WIDTH-sum(WIDTH//p for p in small)
    retained += sum(1+(WIDTH-1)//(p*q) for p, q in combinations(small, 2))
    assert retained == 179_067 and variance == 9_371_515
    assert retained*survival < 79_100*scale
    two = arb(2)
    overflow = (-arb(2)*(CAP-79_100)**2/variance).exp()
    assert overflow < two**-1032
    assert WINDOWS < 128 and WIDTH < 2**19 and N == 332_192_810
    log_cells = N//2 + 3*MODES_BITS + 27
    short_exp = bits + log_cells + CELL_BITS + 7 - K_BITS
    assert short_exp < -469_000
    tail = WINDOWS*WIDTH*(two**(1-MODES_BITS)+two**(N//2+1-K_BITS))
    error = WINDOWS*(overflow+two**(bits-K_BITS))+two**short_exp+2*tail
    assert error < two**-1024
    ratio = (arb(product)/scale)*(1+two**-492)
    assert ratio < arb('29.629416')
    rho = 2*ratio/(CELL_BITS*two.log())
    mark = (1+two**-1000)*2*ratio/((CELL_BITS-2*MODES_BITS-1)*two.log())
    assert mark < arb('0.000003423')
    odd = mark*(CAP+arb(23)/528*(WIDTH-CAP))*(1+two**-23)
    assert odd < arb('0.497')
    assert 14*rho+two**short_exp < arb('0.00004433')
    minimum = ((arb(1)/2-two**short_exp)/rho).ceil().unique_fmpz()
    assert minimum == 157_909 and (minimum-1)*rho+two**short_exp < arb(1)/2
    print("First-stage cap, conditional mean upper, sum of squared changes",
          retained, (arb(retained*survival)/scale).str(11), variance)
    print("Modulus ratio, raw odd upper per window, 14 guesses upper, minimum guesses",
          ratio.str(11), odd.str(11), (14*rho+two**short_exp).str(11), minimum)
    print("Log2 bounds on short cells, overflow, pooled parity gain",
          short_exp, (overflow.log()/two.log()).str(11), (error.log()/two.log()).str(11))
    mean = arb.pi()/(2*arb(3).sqrt())
    # Smallest frequency is pi*sqrt(3)/6 > 9/16. Charge one signed
    # frequency per mode before any grouping into common shells.
    excursion = 4*two**83_048_199 / two**(arb(N)/4)
    assert mean-excursion > arb(1)/2 and mean+excursion < arb(3)/2


def modes(limit):
    """Twice the real coefficient, grouped by 4u²+3v²."""
    shells = Counter()
    for u in range(-isqrt(limit//4), isqrt(limit//4)+1):
        for v in range(-isqrt(limit//3), isqrt(limit//3)+1):
            k = 4*u*u+3*v*v
            if k <= limit:
                shells[k] += (2, 1, -1, -2, -1, 1)[u % 6]*(1-2*(v % 2))
    assert shells.pop(0) == 2
    return sorted((k, w) for k, w in shells.items() if w)


def smoothed(labels, limit):
    """Poisson dual sum with a fixed linear taper in squared frequency."""
    j0 = CDLL(None).j0
    j0.argtypes = [c_double]
    j0.restype = c_double
    score = np.ones(len(labels))
    radii = np.sqrt(labels)
    for k, twice_weight in modes(limit):
        angle = pi*sqrt(k)/6 * radii
        wave = np.fromiter(map(j0, angle), dtype=np.float64, count=len(labels))
        test = arb.pi()*(arb(k)*int(labels[0])).sqrt()/6
        assert abs(test.bessel_j(0)-wave[0]) < arb('1e-10')
        score += (1-k/(limit+1))*twice_weight/2 * wave
    return score*pi/(2*sqrt(3))


def norm_counts(labels):
    """Independent positive x²+3y² count. y is 2 mod 4."""
    shifts = 3*np.arange(2, isqrt(int(labels[-1])//3)+1, 4, dtype=np.int64)**2
    counts = np.empty(len(labels), dtype=np.int64)
    for pos in range(0, len(labels), 64):
        values = labels[pos:pos+64, None] - shifts
        roots = np.sqrt(np.maximum(values, 0)).astype(np.int64)
        counts[pos:pos+64] = ((roots > 0) & (roots*roots == values)).sum(axis=1)
    return counts


def reduced(q):
    """Exhaust all starts of a reduced family. Windows overlap."""
    x = 1 << 27
    step = 24*q
    first = (x+step-1)//step
    width = 16
    labels = 1+12*q+step*np.arange(first, 2*first+width-1)
    assert fmpz(q).is_prime() and x < labels[0] < labels[-1] < 3*x < q**3
    assert np.all(labels % 24 == 13)
    counts = norm_counts(labels)
    primes = np.array([bool(fmpz(int(n)).is_prime()) for n in labels])
    assert np.all(counts[primes] == 1)
    estimates = smoothed(labels, 512)
    ticks = np.rint(estimates*SCALE).astype(np.int64)
    # Re-evaluate near rounding boundaries using interval arithmetic.
    close = abs(estimates*SCALE-ticks) > 0.499
    for index in np.flatnonzero(close):
        exact = arb(1)
        for k, twice_weight in modes(512):
            angle = arb.pi()*(arb(k)*int(labels[index])).sqrt()/6
            exact += (1-arb(k)/513)*twice_weight/2*angle.bessel_j(0)
        exact *= arb.pi()/(2*arb(3).sqrt())
        assert abs(exact*SCALE-int(ticks[index])) < arb(1)/2
    eligible = np.array([gcd(int(n), W) == 1 for n in labels])
    scores = np.where(eligible, abs(ticks-SCALE), np.inf)
    # Start determines the entire window. Precompute only to avoid
    # repeating work on its overlap with the adjacent starts.
    def windows(values):
        return np.lib.stride_tricks.sliding_window_view(values, width)

    truth = windows(counts).sum(axis=1) % 2
    guessed = np.rint(windows(ticks).sum(axis=1)/SCALE).astype(np.int64) % 2
    sizes = windows(eligible).sum(axis=1)
    assert min(sizes) > 0
    uniform = (windows(primes).sum(axis=1)/sizes).sum()
    picks = np.arange(first)+windows(scores).argmin(axis=1)
    print("q, starts, even correct, smooth correct, selected primes, uniform expected",
          q, first, int(sum(truth == 0)), int(sum(guessed == truth)),
          int(primes[picks].sum()), round(float(uniform), 4))
    print("Labels, prime count, composite marks, smoothed count range",
          len(labels), int(primes.sum()), int((counts % 2).sum()-primes.sum()),
          round(float(estimates.min()), 6), round(float(estimates.max()), 6))


if __name__ == "__main__":
    ctx.prec = 192
    prediction_bounds()
    print("Nonzero shells", len(modes(512)))
    for candidate in (757, 769, 787):
        reduced(candidate)
