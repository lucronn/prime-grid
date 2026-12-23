"""Whole frequency classes for the guarded two-square experiment."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt, prod

import numpy as np
from flint import fmpz_poly

from prime_norm_window_heat import count_signed


@lru_cache(None)
def powers(period):
    """Prime powers of the tiny, user-chosen transform periods."""
    result = []
    for p in range(2, period+1):
        e = 0
        while period % p == 0:
            e += 1
            period //= p
        if e:
            result.append((p, e))
    return result


def dilation(m, b):
    ratio = Fraction(1)
    for p, exponent in powers(b):
        if p % 4 == 1:
            order = 0
            while m % p == 0:
                order += 1
                m //= p
            ratio *= Fraction(1+order+2*exponent, 1+order)
    return ratio


def coefficient(a, b, d):
    """Translation coefficient per squared radius for a reduced phase."""
    if b % 2:
        sign = (-1)**(b//2)
        turns = (-pow(4*a, -1, b)*d) % b
        return sign/b*np.exp(2j*np.pi*turns/b)
    if b % 4 == 0:
        turns = (-pow(a, -1, b)*(d//4)) % b
        return np.where(d % 4 == 0, 2*1j**a/b*np.exp(2j*np.pi*turns/b), 0)
    c = b//2
    turns = (-pow(8*a, -1, c)*d) % c
    return np.where(d % 4 == 2, (-1)**(c//2)/c*np.exp(2j*np.pi*turns/c), 0)


def gaussian_check():
    """The two separable Gaussian sums are truncated independently."""
    stats = Counter()
    scale = 1.25
    integers = np.arange(-6, 7)
    for b in range(1, 21):
        points = np.arange(-6*b, 6*b+1)
        norm = points[:, None]**2+points**2
        weight = np.exp(-np.pi*scale*norm/b**2)
        for a in range(b):
            if gcd(a, b) > 1:
                continue
            dual = np.exp(np.pi*(-1/scale+2j*a/b)*integers**2).sum()**2/scale
            spatial = np.sum(weight*coefficient(a, b, norm))
            assert abs(spatial-dual) < 1e-12
            stats["series"] += 1
            stats["wrong phase"] += int(abs(spatial.conjugate()-dual) > 1e-8)
    assert stats["wrong phase"]
    print("Gaussian", dict(stats))


def compact_check():
    """Compare a full-period FFT and reduced, radial, translated counts."""
    stats = Counter()
    counts = np.array(count_signed(38*32**2))
    for period in range(1, 33):
        residues = np.arange(period)
        k = (residues[:, None]**2+residues**2) % period
        for m in (5, 13, 21, 37):
            axis = np.arange(-isqrt(m*period**2+period**2), isqrt(m*period**2+period**2)+1)
            delta = axis[:, None]**2 + axis**2 - m*period**2
            x, y = np.nonzero(abs(delta) < period**2)
            s = delta[x, y]/period**2
            values = (1-s*s)**3*(1+s-9*s*s)
            histogram = np.zeros((period, period))
            np.add.at(histogram, (axis[x] % period, axis[y] % period), values)
            spectrum = np.fft.fft2(histogram)/period**2
            for numerator in range(period):
                common = gcd(numerator, period)
                a, b = numerator//common, period//common
                full = np.sum(spectrum*np.exp(2j*np.pi*(numerator*k % period)/period))
                d = np.arange(1-b*b, b*b)
                offset = d/(b*b)
                profile = (1-offset**2)**3*(1+offset-9*offset**2)
                terms = counts[m*b*b+d]*profile*coefficient(a, b, d)
                assert abs(terms.sum()-full) < 1e-10
                stats["phases"] += 1
                stats["fractional terms needed"] += int(abs(terms[b*b-1]-full) > 1e-8)
                if common > 1:
                    stats["reduced"] += 1
                    wrong = counts[m*period**2]*coefficient(a, b, 0)
                    stats["wrong dilation"] += int(abs(wrong-terms[b*b-1]) > 1e-8)
    assert stats["wrong dilation"] and stats["fractional terms needed"]
    print("signed compact", dict(stats))


def relative_density(p, e, r):
    """Local mass times p**e for labels coprime to the period."""
    h = 0
    while h < e and r % p == 0:
        h += 1
        r //= p
    if p == 2:
        if h >= e-1:
            return 1
        return 2 if r % 4 == 1 else 0
    if p % 4 == 3:
        if h == e:
            return Fraction(1, p) if e % 2 else 1
        return 0 if h % 2 else Fraction(p+1, p)
    if h == e:
        return (e+1)**2 - Fraction(e*(e+2), p)
    return (h+1)*(h+1-Fraction(h+3, p))


def central_vectors(m, period):
    """Exact shell on a grid of mesh 1/period, reduced to one period."""
    total = m*period**2
    vectors = np.zeros((period, period), dtype=int)
    for x in range(-isqrt(total), isqrt(total)+1):
        rem = total-x*x
        y = isqrt(rem)
        if y*y == rem:
            vectors[x % period, y % period] += 1
            if y:
                vectors[x % period, -y % period] += 1
    return vectors


def mass_check():
    stats = Counter()
    peak = Fraction(0)
    counts = count_signed(85)
    for period in range(1, 97):
        primes = powers(period)
        masses = [Fraction(prod(relative_density(p, e, r) for p, e in primes), period)
                  for r in range(period)]
        assert sum(masses) == 1
        indices = np.arange(period)
        k = (indices[:, None]**2+indices**2) % period
        support = set(k.ravel())
        assert support == {r for r, value in enumerate(masses) if value > 0}
        assert min(masses) >= 0
        peak = max(peak, period*max(masses)**2)
        stats["residues"] += period
        stats["absent"] += period-len(support)
        for m in (5, 13, 21, 37, 65, 85):
            vectors = central_vectors(m, period)
            assert vectors[0, 0] == counts[m]
            assert vectors.sum() == counts[m]*dilation(m, period)
            transformed = np.fft.fft2(vectors)/period**2
            assert np.max(abs(transformed.imag)) < 1e-12
            actual = np.bincount(k.ravel(), weights=transformed.real.ravel(), minlength=period)
            if all(p % 4 != 1 for p, _ in primes):
                assert np.max(abs(transformed-counts[m]/period**2)) < 1e-12
                stats["uniform vectors"] += period**2
            if gcd(m, period) == 1:
                expected = np.array(masses, dtype=float)*counts[m]
                assert np.max(abs(actual-expected)) < 1e-11
                stats["unit classes"] += period
            else:
                stats["nonunits"] += 1
                stats["unit errors"] += int(np.max(abs(actual-np.array(masses, dtype=float)*counts[m])) > 1e-8)
            twists = np.fft.ifft(actual)*period
            for numerator, value in enumerate(twists):
                common = gcd(numerator, period)
                b = period//common
                central = coefficient(numerator//common, b, 0)*counts[m]
                assert abs(value-central*dilation(m, b)) < 1e-10
                stats["twists"] += 1
                stats["integral subtraction zero"] += int(abs(value-central) < 1e-10)
    assert peak == Fraction(833**2, 65**3)
    assert stats["unit errors"]
    print("narrow support", dict(stats), "peak squared", peak)


@lru_cache(None)
def cyclotomic(period):
    x = fmpz_poly([0, 1])
    result = x**period-1
    for d in range(1, period):
        if period % d == 0:
            result = result//cyclotomic(d)
    return result


def exact_classes():
    """Sum integer phase histograms modulo the cyclotomic polynomial."""
    stats = Counter()
    for period in (*range(1, 33), 45, 60, 65):
        for m, original in ((29, 8), (41, 8), (77, 0), (221, 16)):
            if gcd(period, m) > 1:
                continue
            square = m*period**2
            vectors = Counter()
            for y in range(isqrt(square//2)+1):
                x = isqrt(square-y*y)
                if x*x+y*y == square:
                    assert x > y > 0
                    for u in (-x, x):
                        for v in (-y, y):
                            vectors[u % period, v % period] += 1
                            vectors[v % period, u % period] += 1
            rows = [[0]*period for _ in range(period)]
            for i in range(period):
                for j in range(period):
                    row = rows[(i*i+j*j) % period]
                    for (u, v), number in vectors.items():
                        row[(-i*u-j*v) % period] += number
            for r, row in enumerate(rows):
                predicted = original*period*prod(relative_density(p, e, r) for p, e in powers(period))
                assert int(predicted) == predicted
                row[0] -= int(predicted)
                assert not fmpz_poly(row) % cyclotomic(period)
                stats["classes"] += 1
                stats["nonconstant phase histograms"] += int(any(row[1:]))
    print("cyclotomic", dict(stats))


if __name__ == "__main__":
    gaussian_check()
    compact_check()
    mass_check()
    exact_classes()
