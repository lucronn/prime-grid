"""Compare heat-smoothed quarter scores with independent modular-square histograms."""

from math import exp, gcd, isqrt, pi, sqrt

import numpy as np

from principal_mersenne_quarter import character, divisors
from principal_mersenne_runs import prime_table


def histogram_spectrum(m, u, stop):
    """Direct Fourier evaluation of the six centered sums, using positive frequencies."""
    x = np.arange(m, dtype=np.int64)
    squares = np.bincount(x*x % m, minlength=m)
    gauss = np.fft.ifft(squares, norm="forward")
    k = np.arange(1, stop+1, dtype=np.int64)
    four = np.array([0, 1, 0, -1])[k % 4]
    five = np.array([0, 1, -1, -1, 1])[k % 5]
    seven = np.array([0, 1, 1, -1, 1, -1, -1])[k % 7]
    twist = character(u, m)

    def difference(freq):
        return gauss[freq % m].imag - twist*gauss[(u*freq) % m].imag

    combined = -2*four*gauss[k % m].real
    combined += sqrt(7)*character(m, 7)*seven*gauss[(7*k) % m].real
    combined += difference(k) + sqrt(5)*character(m, 5)*five*difference(5*k)
    combined[k % m == 0] = 0
    return combined/(pi*k)


def grouped_term(m, u, k):
    g = gcd(k, m)
    if g in (1, m):
        return 0.0
    d, ell = m//g, k//g
    if d % 8 == 1:
        four = (0, 1, 0, -1)[ell % 4]
        weight = 2*four + sqrt(7)*character(ell, 7)
    else:
        assert d % 8 == 7
        weight = (1-character(u, g))*(1+sqrt(5)*character(ell, 5))
    return weight*character(ell, d)*sqrt(d)/(pi*ell)


def spectral_checks():
    comparisons = 0
    for p in (5, 7, 11, 13, 17):
        m = (1 << p)-1
        lower = 2*p+1
        stop = max(8*lower, min(m+3, 10_000))
        k = np.arange(1, stop+1)
        for u in (1, 3, 5, 7):
            literal = histogram_spectrum(m, u, stop)
            exact = np.array([grouped_term(m, u, j) for j in range(1, stop+1)])
            np.testing.assert_allclose(literal, exact, atol=1e-9, rtol=1e-12)
            assert np.all(exact[:lower-1] == 0)
            comparisons += stop
            for scale in (1, p):
                kernel = np.exp(-scale*(k/lower)**2)
                direct = float(literal @ kernel)
                predicted = float(exact @ kernel)
                assert abs(predicted-direct) < 1e-8
                if scale == p:
                    assert abs(direct) < 1
                if p == 11 and u == 3:
                    print("p, u, heat scale, first active k, smoothed score",
                          p, u, scale, int(k[exact != 0][0]), round(direct, 10))
    print("direct Fourier comparisons", comparisons)


def grouped_checks():
    groups = 0
    active = 0
    for p in prime_table(79):
        if p < 5:
            continue
        m = (1 << p)-1
        lower = 2*p+1
        for g in divisors(m)[1:-1]:
            assert g >= lower and (g-1) % (2*p) == 0
            for u in (1, 3, 5, 7):
                first = grouped_term(m, u, g)
                assert first >= 0
                groups += 1
                tail = 0.0
                for j in range(2, 13):
                    if gcd(j, m//g) != 1:
                        continue
                    term = grouped_term(m, u, g*j)
                    assert abs(term)*j <= first*(1+1e-14)
                    # Remove the common leading exponential to avoid underflow.
                    tail += abs(term)*exp(-(g/lower)**2*(j*j-1))
                if first:
                    active += 1
                    assert tail < 0.027*first
    print("proper-divisor groups, active groups", groups, active)


def limits():
    assert 1/(2*(exp(3)-1)) < 0.027
    assert 0.973*(2+sqrt(7)) > pi
    for p in (335_544_235, 500_000_000):
        lower = 30*p+1
        inner = isqrt(lower**2*p//8)
        outer = isqrt(lower**2*p)
        assert inner < (1 << 47) and outer < lower**2
        # sqrt(M/q) exp(-p/8) > 2^(5p/16-24) > 2^(p/4).
        assert p > 384
        print("p bound, first eligible factor, inner limit, outer limit, possible j",
              p, lower, inner, outer, (outer-1)//(2*p)-14)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    spectral_checks()
    grouped_checks()
    limits()
