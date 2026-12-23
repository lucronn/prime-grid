"""Integer and Fourier controls for endpoint, contour and rotation formulas."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod

import numpy as np
from flint import arb, ctx

from prime_norm_window_heat import count_signed
from structure import primes_through


def corners(n, tight):
    """Coefficients of two ordinary prefixes at a time, before and after sharing."""
    h = F(n, n+1) if tight else 1-F(1, 4*n)
    slack = F(1, 8*n)
    terms = Counter()
    for i in range(2*n+tight):
        lower = n-1+slack-i*h if tight else n-(i+1)*h
        upper = 2*n-1+slack-i*h
        for x, sign in ((i*h, -1), ((i+1)*h, 1)):
            if x:
                terms[x, upper] += sign
                if lower > 0:
                    terms[x, lower] -= sign
    assert all(abs(s) == 1 for s in terms.values())
    assert len(terms) == 6*n-2+2*tight
    assert len({x for x, y in terms}) == 2*n+tight
    assert len({y for x, y in terms}) == (2*n+1 if tight else 3*n)
    return h, terms


def endpoints():
    stats = Counter()
    for n in (3, 7, 15, 31):
        for tight in (0, 1):
            h, values = corners(n, tight)
            scale = lcm(8*n, h.denominator)*2
            width = int(h*scale)
            eps = scale//(8*n)
            prefixes = [(int(x*scale), int(y*scale), sign) for (x, y), sign in values.items()]
            for level in range(4*n):
                for error in (0, 1, eps-1, eps):
                    for start in range(0, 2*n*scale+1, width):
                        for offset in (-1, 0, 1):
                            x = start+offset
                            y = level*scale+error-x
                            if not (0 < x < 2*n*scale and 0 < y < 2*n*scale):
                                continue
                            answer = sum(sign for a, b, sign in prefixes if x < a and y <= b)
                            assert answer == (n <= level < 2*n)
                            stats["boundaries"] += 1
                            stats["last bin"] += int(tight and answer and x >= 2*n*width)
        matrix = np.fromfunction(lambda i, j: (i+j >= n) & (i+j < 2*n),
                                 (2*n, 2*n), dtype=int).astype(int)
        for reverse_x, reverse_y in product((False, True), repeat=2):
            table = matrix[::-1 if reverse_x else 1, ::-1 if reverse_y else 1]
            padded = np.pad(table, ((0, 1), (0, 1)))
            diffs = np.diff(np.diff(padded, axis=0), axis=1)
            assert np.count_nonzero(diffs) == 6*n-2+(reverse_x != reverse_y)
            assert np.max(np.abs(diffs)) == 1
            stats["orientations"] += 1
        for j in range(n):
            i = n-1-j
            for threshold in range(i+1, i+n):
                assert i < threshold <= i+n-1
                assert not matrix[i, j] and not matrix[i+n, j+1]
                assert matrix[i+1, j] and matrix[i+n, j]
                stats["conflicts"] += 1
    print("prefix", dict(stats))


def orbit_test():
    """Equal height forces (c*r+d*L)^2+(c*g)^2=L^2."""
    stats = Counter()
    for length in (32, 64, 128, 256, 512):
        for imag in (4, 8, 16):
            for r in range(2, length, 4):
                for c in range(1, length//imag+1):
                    t = length**2-(c*imag)**2
                    a = isqrt(t)
                    if a*a == t:
                        assert a == 0 and r % imag != 0
                        assert (c*r) % length
                        stats["excluded"] += 1
                stats["nodes"] += 1
    # A non-dyadic period can permit another unit-length rational direction.
    assert 3**2+4**2 == 5**2
    print("orbit", dict(stats))


def tilt_controls():
    stats = Counter()
    for primes in ((3,), (3, 5), (3, 5, 7)):
        base = prod(primes)
        for extra in (1, 2, 3, 5, 7):
            length = 4*base*extra
            x = np.arange(length)
            squares = np.bincount(x*x % length, minlength=length)
            # Compute the full ordered norm histogram by cyclic translation.
            counts = sum(int(squares[r])*np.roll(squares, r) for r in np.flatnonzero(squares))
            assert sum(counts) == length**2
            for n in (13, 29, 37):
                local = {p: 2*((x-n) % p == 0) - 1*(x % p == 0) - 1*((x-2*n) % p == 0)
                         for p in primes}
                expected = prod(F(p-(-1)**(p//2), p) for p in primes)
                full = 2*(x % 4 == 1)*prod(1+v for v in local.values())
                assert int(counts @ full) == length**2*expected
                centered = np.roll(counts*full, -n)
                transform = np.fft.fft(centered)/sum(centered)
                symmetric = np.array_equal(centered, np.roll(centered[::-1], 1))
                if extra in (1, 2) or extra in primes:
                    assert symmetric
                    predicted = np.ones(length)
                    for k in range(length):
                        denominator = length//gcd(k, length)
                        odd = denominator
                        while odd % 2 == 0:
                            odd //= 2
                        if denominator//odd > 4 or base % odd:
                            predicted[k] = 0
                            continue
                        numerator = k*denominator//length
                        for p in primes:
                            if odd % p == 0:
                                phase = numerator*n*pow(denominator//p, -1, p) % p
                                predicted[k] *= (2-2*np.cos(2*np.pi*phase/p))/p
                    assert max(abs(transform-predicted)) < 1e-12
                    stats["local frequencies"] += length
                else:
                    assert not symmetric
                    for k in range(length):
                        denominator = length//gcd(k, length)
                        if denominator % extra == 0:
                            assert abs(transform[k]) <= 1/extra+1e-12
                            stats["extra"] += 1
                wrong = 2*(x % 4 == 1)*prod(1+((x-n) % p == 0)-1*(x % p == 0) for p in primes)
                values = np.roll(counts*wrong, -n)
                assert not np.array_equal(values, np.roll(values[::-1], 1))
                stats["unreflected failures"] += 1
                for cutoff in (1, 3, 7, 15, base):
                    partial = np.zeros(length, dtype=int)
                    square_mean = F(0)
                    for size in range(len(primes)+1):
                        for group in combinations(primes, size):
                            d = prod(group)
                            if d <= cutoff:
                                partial += prod(local[p] for p in group)
                                square_mean += F(6**size, d)
                    partial *= 2*(x % 4 == 1)
                    assert int(partial @ partial) == length*square_mean
                    stats["negative weights"] += int(sum(partial < 0))
                    stats["means"] += 1
    assert stats["negative weights"]
    print("local tilt", dict(stats))


def rotation_test():
    """Finite angular averages versus the Fourier formula with the real output."""
    stats = Counter()
    for limit in (96, 216, 456):
        norms = count_signed(limit)
        order = 2*limit+1
        for last in (37, 61, 85):
            for exponent in (1, 3, 5):
                coefficients = np.zeros(order)
                radius = np.exp(-exponent/limit)
                for k, weight in enumerate((1, 3, 5)):
                    label = last-24*k
                    if label > 0:
                        for m, count in enumerate(norms):
                            coefficients[(m-label) % order] += weight*count*radius**(m-label)/8
                circle = np.fft.ifft(coefficients)*order
                for shifts in ((0,), (1, 7), (0, 3, 4, 21)):
                    weights = np.arange(1, 1+len(shifts), dtype=float)
                    weights /= sum(weights)
                    estimates = sum(w*np.roll(circle, -s) for w, s in zip(weights, shifts))
                    observed = np.mean((estimates.real-coefficients[0])**2)
                    moment = 0.
                    for h in range(1, limit+1):
                        power = sum(w*np.exp(2j*np.pi*s*h/order) for w, s in zip(weights, shifts))
                        moment += (coefficients[h]+coefficients[-h])**2*abs(power)**2/2
                    assert abs(moment-observed) < 1e-9*observed
                    stats["real variances"] += 1
                mean = np.mean(abs(circle))
                density = abs(circle)/mean
                assert abs(np.mean(abs(circle)**2/density)-mean**2) < 1e-9*mean**2
                assert abs(np.mean(circle)-coefficients[0]) < 1e-10
                stats["optimal densities"] += 1
    print("irregular", dict(stats))


def amplifier(values, primes):
    return sum((-1)**(p//2)*(p*(values % p == 0)-1) for p in primes)


def dual_test():
    stats = Counter()
    for p in primes_through(73)[1:]:
        hist = Counter((u*u+v*v) % p for u in range(p) for v in range(p))
        for sign in (-1, 1):
            for offset in range(p):
                value = sum(weight*amplifier(sign*m+offset, [p]) for m, weight in hist.items())
                assert value == p*(p*(offset == 0)-1)
                stats["local twists"] += 1
    for n in (53, 109, 197, 317, 557, 773, 1013):
        assert n % 8 == 5 and n in primes_through(n)
        labels = ((n, 9), (n-24, 2), (n+24, 5))
        limit = 3*n
        norms = np.array(count_signed(limit))
        period = 4*limit+1
        h = np.arange(-n, 0)
        m = n+h
        tilt = 2*(m % 4 == 1)
        for p in (3, 5):
            tilt *= 1+2*(h % p == 0)-1*(m % p == 0)-1*((m-2*n) % p == 0)
        primes = [7, 11, 13]
        direct = amplifier(m, primes)
        wrong = amplifier(h, primes)
        for exponent in (1, 3):
            rho = np.exp(-exponent/n)
            spectrum = np.zeros(period)
            entries = np.arange(len(norms))
            for label, weight in labels:
                j = entries-label
                spectrum[j] += weight*norms*rho**j/8
            circle = np.fft.ifft(spectrum)*period
            for shifts in ((0,), (2, 9), (0, 6, 17, 23)):
                weights = np.arange(1, len(shifts)+1, dtype=float)
                weights /= sum(weights)
                signal = sum(w*np.roll(circle.real, -s) for w, s in zip(weights, shifts))
                aperture = sum(w*np.exp(2j*np.pi*s*h/period) for w, s in zip(weights, shifts))
                kernel = np.zeros(period, dtype=complex)
                factor = aperture*(1+h/n)*rho**(-h)*tilt
                kernel[h] = factor*direct
                wave = np.fft.ifft(kernel)*period
                scalar = np.mean(signal*wave.conjugate())
                left = sum(weight*np.where(label+h >= 0, norms[np.maximum(label+h, 0)], 0)
                           for label, weight in labels)
                right = sum(weight*norms[label-h] for label, weight in labels)
                test = abs(aperture)**2*(1+h/n)*tilt/16
                forward = sum(test*direct*left)
                reflected = sum(test*direct*right*rho**(-2*h))
                assert abs(scalar-forward-reflected) < 1e-8
                stats["reflected needed"] += abs(reflected) > 1e-8
                bad = sum(test*wrong*(left+right*rho**(-2*h)))
                stats["displaced failures"] += abs(bad-scalar) > 1e-8
                mean_abs = np.mean(abs(signal))
                assert abs(scalar) <= np.max(abs(wave))*mean_abs+1e-8
                assert np.max(abs(wave)) < (n+8*13**2*(1+sum(primes)))*2*5**2
                nonzero = abs(signal) > 0
                density = abs(signal[nonzero])/mean_abs
                scores = signal[nonzero]/density
                assert np.allclose(abs(scores), mean_abs)
                assert abs(np.sum(density*scores)/period-spectrum[0]) < 1e-8
                stats["dual tests"] += 1
    assert stats["reflected needed"] and stats["displaced failures"]
    print("amplifier", dict(stats))


def physical_bounds():
    with ctx.workprec(160):
        ln2 = arb(2).log()
        cutoff = 256*ln2
        sum_inv = arb(1).exp()*(1+cutoff).log()
        assert sum_inv < 15
        assert 1.5*15 < 33*ln2
        assert 6*15 < 130*ln2
        assert -arb(1_000_000)/256+10*15/ln2 < -3600
        assert 2_000_000+40 < 330_000_000
        assert 10_000_000*2+3*1_000_000+100 < 166_096_400
        assert 3*1_000_000+100-(10_000_000-1_000_000)//2 < -1_000_000
        assert 2*(33+67+3)+132+7 < 400
        assert 158_730_940//2-32 > 23_000_000
        d, q, t = 1_000_000, 29_000_000, 100_000_000
        assert 3*d+2*q+t+200-166_096_400 < -5_000_000
        assert 3*d+q+200-(t-d-q)//2 < -2_000_000
        assert 2*q+100 < 332_192_810
        assert q-30-110-3*d-8 > 25_000_000
        assert 29*65536+(332_192_840+15)//16+6060 < 23_000_000
        assert 2*25_000_000-2*67-2 > 49_999_800
        print("harmonic ceiling", float(sum_inv), "second moment bits", 132)


if __name__ == "__main__":
    endpoints()
    orbit_test()
    tilt_controls()
    rotation_test()
    dual_test()
    physical_bounds()
