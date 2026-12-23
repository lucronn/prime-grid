"""Two triangular windows, support coverage and physical constants."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd

import numpy as np

from prime_cube_compact import LOG_HI, LOG_LO


def triangular(q, a, b, start, step, stats):
    width = q//32
    center = q - width
    e = q.bit_length() - 1
    H = 1 << (e//2 + 5)
    t = np.arange(1-H, H)
    params = (start + step*t) % q
    values = (a*params**2 + b*params) % q
    weight = (H - abs(t)) / H**2
    tent = np.maximum(0, width - abs(values - center)) / width
    measured = np.dot(tent, weight)

    # Fourier coefficients of the high-index tent, independently of the assigned labels.
    frequency = np.arange(q)
    pulse = np.fft.fft((frequency < width).astype(float))
    coeff = abs(pulse)**2 / (q*width) * np.exp(-2j*np.pi*((frequency*center) % q)/q)
    mean = np.fft.ifft(np.bincount(values, weights=weight, minlength=q)) * q
    assert abs(measured - np.dot(coeff, mean)) < 1e-9
    assert abs(abs(coeff).sum() - 1) < 1e-9 and abs(coeff[0] - 1/32) < 1e-9
    assert max(abs(coeff[32::32]), default=0) < 1e-9
    Q = q // np.gcd(a*step**2*frequency, q)
    active = (frequency % 32 != 0) & (Q >= 4)
    upper = np.maximum(np.sqrt(2 / Q), np.sqrt(Q/2)/H)
    assert np.all(abs(mean[active]) <= upper[active] + 1e-9)
    stats["windows"] += 1
    stats["tested frequencies"] += int(active.sum())

    # The first and last extracted labels also test the no-wrap step argument.
    period = q // gcd(a*step**2, q)
    slope = step*(2*a*start + b)
    k = min(range(1, 33), key=lambda i: abs((i*period*slope + q//2) % q - q//2))
    delta = (k*period*slope + q//2) % q - q//2
    assert 33*abs(delta) <= q
    shift = period*k
    if shift < len(values):
        x, y = values[:-shift], values[shift:]
        keep = (x < 15*q//16) & (y < 15*q//16)
        assert np.all((y-x)[keep] == delta)
        stats["unwrapped differences"] += int(keep.sum())


def longest(q, a, b, c, start=0, step=1):
    """Largest run in a cyclic order, with at most 32K parameters in memory."""
    period = q // gcd(step, q)
    first, previous, maximum = None, None, 0
    for lo in range(0, period, 1 << 15):
        t = np.arange(lo, min(period, lo + (1 << 15)))
        params = (start + step*t) % q
        values = (a*params**2 + b*params + c) % q
        outside = t[values >= 15*q//16]
        if len(outside):
            if first is None:
                first = outside[0]
            else:
                maximum = max(maximum, outside[0] - previous - 1)
            if len(outside) > 1:
                maximum = max(maximum, np.diff(outside).max() - 1)
            previous = outside[-1]
    if first is None:
        return period
    return int(max(maximum, period - previous + first - 1))


def windows():
    stats = Counter()
    for e, a, b, start, step in product(range(5, 13), (4, 12, 16, 48), (1, 5), (0, 7), (1, 3, 4, 8)):
        q = 1 << e
        triangular(q, a, b, start, step, stats)
        run = longest(q, a, b, 0, start, step)
        stats["longest small run"] = max(stats["longest small run"], run)
    q = 1 << 22
    cutoff = 2 * (1 << (22//2 + 5))
    for a, b, c in ((4, 1, 0), (12, 5, 7), (0, 1, 0)):
        size = longest(q, a, b, c)
        if a:
            assert q // gcd(q, a) >= 2**20 and size < cutoff
        else:
            assert size == 15*q//16 > cutoff
        print("large run", a, b, c, size, "cutoff", cutoff)
    print("triangles", dict(stats))


def moments():
    for power in range(97):
        for i in range(power + 1):
            assert (power + 1)**2 * comb(power, i) * 8**i <= 4**power * 9**i
    assert F(332192840, 3*111070928) < F(".997")
    assert 11 * F(8, 9) * F(27, 4) == 66
    # Successive ratios of (3m+1)(32/33)^m drop below 1 by m=33.
    assert max((3*m+1) * F(32, 33)**m for m in range(35)) < 38
    assert F(16*38, 1) / F(".003") < 2**18
    log_n_min, log_n_max = 111070928*LOG_LO, 111070929*LOG_HI
    assert 1 + log_n_max < 77_000_000
    assert (1 - 21*LOG_HI / log_n_min) * (F(".60459")*21*LOG_LO - 1) > F("7.7")
    assert F(1, 2) * (1 - LOG_HI/log_n_min) > F(".49")
    assert 1 - F(".49") + F(".49")**2 < F(".751")
    assert 77_000_000 * F(".751") / F("7.7") < 2**23
    assert F(121, 2*(2**21 - 11)) < LOG_LO
    assert (2*F(11, 4))**2 * 2**(23*11) < 2**(129*2)
    assert 18 - 2 + 1 + 129 == 146
    print("multiplicity inequalities", sum(range(1, 98)), "second moment exponent", 146)


def physical():
    e, h, n_low = 111070929, 55535036, 111070928
    assert e == n_low + 1 and 166096820 - 55025891 == e
    assert F(2**26, 74183633) + F(1, 2**100) < F(15, 16)
    assert F(2**26, 74183633) > F(1, 2)
    assert 2*(h-3) + 6 == 111070072
    assert 2**16 >= 2*32**2
    window_bits = (e-1)//2 + 5
    assert 2*window_bits == e - 1 + 10
    assert 2**33 - F(3*2**34, 160) > e*LOG_HI
    assert 2**34 > 8*10**9
    run_bits = window_bits + 1
    assert run_bits == 55535470
    assert 6*(2**21 - 1) < 2**24
    print("log bounds, count runs, required parity runs, probability at the query cap",
          n_low - 146 - run_bits, n_low - run_bits - 25, 24 + 27 + run_bits - n_low)
    assert 95_662_144 < 2**27


if __name__ == "__main__":
    windows()
    moments()
    physical()

