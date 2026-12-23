"""Independent local Fourier, translated box and exponent checks for grouped radii."""

from collections import Counter
from math import gcd, log, pi, sqrt

import numpy as np
from flint import arb, ctx

from prime_norm_window_turns import H, WIDTHS


def roots(q):
    return np.exp(2j*pi*np.arange(q)/q)


def complete(q, c, d):
    """All unit sums with arguments c, d*n on one period."""
    values = np.zeros(q, dtype=complex)
    unity = roots(q)
    for a in range(1, q):
        if gcd(a, q) == 1:
            values[d*pow(a, -1, q) % q] = unity[c*a % q]
    result = np.fft.ifft(values)*q
    assert max(abs(result.imag)) < 1e-9
    return result.real


def conic(q, label):
    table = [[] for _ in range(q)]
    for x in range(q):
        table[x*x % q].append(x)
    return np.array([(x, y) for x in range(q) for y in table[(label-x*x) % q]])


def local_tests():
    stats = Counter()
    for q in (5, 7, 9, 11, 25, 27, 49, 64, 81, 128, 256, 512, 729):
        label = 13
        units = np.array([gcd(t, q) == 1 for t in range(q)])
        twist = 5 if q % 5 else 3
        phase = q//4 if q % 2 == 0 else 0
        constant = 2 if phase else 1 if q % 4 == 1 else -1
        values = complete(q, phase-label, -twist**2)
        assert abs(np.mean(values**2)-units.sum()) < 1e-8
        assert np.mean(values**2*units) >= units.sum()**2/q-1e-8
        assert max(abs(values)) <= (6 if phase else 2)*sqrt(q)+1e-9
        if phase:
            unshifted = complete(q, -label, -twist**2)
            assert max(abs(values[np.arange(q) % 8 != label % 8])) < 1e-9
            assert len(conic(q, label)) == 2*q
        if q in (9, 81, 729):
            for t in range(1, q, 3):
                a = next(i for i in range(1, q) if (label*i*i-twist**2*t) % q == 0)
                expected = 2*sqrt(q)*np.cos(4*pi*label*a/q)
                assert abs(values[t]-expected) < 1e-9
                assert abs(values[t]) >= 2/sqrt(q)-1e-9
                stats['three-power phases'] += 1
        x, y = conic(q, label).T
        unity = roots(q)
        for u in range(12):
            for v in range(11):
                n = (u*u+v*v) % q
                if not units[n]:
                    continue
                raw = sum(unity[(2*twist*(u*x+v*y)) % q])
                assert abs(raw-constant*values[n]) < 1e-8
                if phase:
                    wrong = unshifted[n]
                    stats['missing dyadic phase'] += int(abs(raw-constant*wrong) > .01)
                stats['local transforms'] += 1
    for factors in ((64, 9, 5), (128, 9, 7), (64, 81, 5)):
        s = int(np.prod(factors))
        x, y = conic(s, 13).T
        unity = roots(s)
        pieces = []
        for q in factors:
            twist = pow(s//q, -1, q)
            shift = q//4 if q % 2 == 0 else 0
            scale = 2 if shift else 1 if q % 4 == 1 else -1
            pieces.append(scale*complete(q, shift-13, -twist**2))
        for u in range(1, 20):
            for v in range(u):
                n = u*u+v*v
                if gcd(n, s) != 1 or n % 24 != 13:
                    continue
                raw = np.sum(unity[(2*(u*x+v*y)) % s])
                combined = np.prod([part[n % len(part)] for part in pieces])
                assert abs(raw-combined) < 1e-8
                stats['twisted products'] += 1
    print('local', dict(stats))


def box(center, width, q):
    sites = np.arange(1-width, width)+center
    weight = 1-abs(sites-center)/width
    return np.bincount(sites**2 % q, weights=weight, minlength=q)


def boxes():
    stats = Counter()
    for q in (64, 128, 320, 448, 1600):
        uniform = np.bincount(np.arange(q)**2 % q, minlength=q)/q
        values = abs(complete(q, q//4-13, -1))
        values *= [gcd(n, q) == 1 for n in range(q)]
        modulus = 3*q
        g = np.tile(values, 3)*(np.arange(modulus) % 3 == 1)
        coeff = np.fft.fft(g)/modulus
        assert np.linalg.norm(coeff) <= sqrt(q)+1e-9
        density = np.fft.ifft(np.fft.fft(uniform)**2).real
        main = 4/9*np.dot(density, values)
        tau = sum(q % i == 0 for i in range(1, q+1))
        assert main >= 4*sqrt(q)/(9*tau*(2+2*log(q))**3)
        residues = np.bincount(np.arange(modulus)**2 % modulus, minlength=modulus)
        mean = np.fft.ifft(residues)**2
        assert abs(coeff @ mean-main) < 1e-8
        denominators = modulus//np.gcd(np.arange(modulus), modulus)
        for width in (3, 13, 91, 167):
            for cx, cy in ((0, 0), (37, -81), (10240, 357)):
                first = box(cx, width, modulus)
                second = box(cy, width, modulus)
                actual = np.fft.ifft(first)*np.fft.ifft(second)*modulus**2
                error = actual-width**2*mean
                assert np.max(abs(error)/denominators) <= 2+1e-8
                bound = 32*q*sqrt(tau*width*(1+log(modulus)))
                assert np.linalg.norm(error) <= bound
                i, j = np.flatnonzero(first), np.flatnonzero(second)
                direct = first[i] @ g[(i[:, None]+j) % modulus] @ second[j]
                assert abs(coeff @ actual-direct) < 1e-7
                stats['translated boxes'] += 1
                stats['frequency bounds'] += modulus
    print('boxes', dict(stats))


def physical():
    two = arb(2)
    log_d = 69_863_450*arb(3).log()/two.log()
    assert 110_730_948 < log_d < 110_730_949
    assert (WIDTHS[0]*WIDTHS[1]) % 3 == 0
    log_s = H-30-22
    assert log_s == 332_192_788 and log_s-log_d > 221_461_800
    assert H-log_d < 221_463_000
    assert 29*32_768+221_463_000/16 < 15_000_000
    assert 29*32_768+(H+210_000)/16 < 22_000_000
    log_j = (log_s-24)//2-300_071
    assert log_j >= 165_796_300
    relative = 221_463_000+1.5*15_000_000+122-1.5*log_j
    assert relative < -4_000_000
    mass = 2*log_j-H-200_060-100+(221_461_800-110_730_949)/2-15_000_000
    unit_peak = 100_000+32+22_000_000+15_000_000-log_s/2
    peak = 100_000+40+2*22_000_000+52_500-log_s/4
    assert mass > 39_000_000 and unit_peak < -128_000_000 and peak < -38_000_000
    assert (1+arb(H).log())/4 < 8*two.log()
    assert 192*(arb('.249')+arb(7)/32-arb(1)/128) > 88
    assert 2**23-3 < 2**23*(1-2**-30)
    assert 16_226_733*320*10**9*8 < 2**67
    print('log2 margins', 'relative', relative, 'mass', mass, 'unit peak', unit_peak,
          'global peak', peak)


if __name__ == '__main__':
    with ctx.workprec(100):
        physical()
    local_tests()
    boxes()
