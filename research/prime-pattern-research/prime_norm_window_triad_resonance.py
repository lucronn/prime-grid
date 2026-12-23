"""Independent finite Fourier tests for the one-resonance approximation on a ternary mesh."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, lcm, pi

import numpy as np
from flint import acb, arb, ctx

from prime_norm_window_comb import subset_sums
from prime_norm_window_triad import compact, masks
from prime_norm_window_triad_check import character, totient


def mobius_table(cap):
    mu = [0, 1]
    for d in range(2, cap+1):
        mu.append(-sum(mu[j] for j in range(1, d) if d % j == 0))
    return mu


def mixed_means():
    stats = Counter()
    for d in (1, 5, 7, 11, 25):
        for e in (1, 5, 7, 11, 25):
            period = lcm(d, e)
            first, stride = np.ogrid[:period, :period]
            for gap in (1, 5, 7, 25, 35):
                def ramanujan(q, n):
                    residues = np.array([a for a in range(q) if gcd(a, q) == 1])
                    table = np.exp(2j*pi*np.outer(np.arange(q), residues)/q).sum(axis=1)
                    return table.real[n % q]

                a = ramanujan(d, first)
                b = ramanujan(e, first+stride*gap)
                mixed = np.mean((first % d == 0)*b)
                paired = np.mean(a*b)
                assert abs(mixed-(totient(e)/d if d % e == gap % e == 0 else 0)) < 1e-10
                assert abs(paired-(totient(e) if d == e and gap % e == 0 else 0)) < 1e-10
                stats['pairs'] += 1
    print('mixed means', dict(stats))


def bump_transform(x):
    """Integral of the compact partition bump times exp(2 pi i x t)."""
    if not x:
        return arb(1)
    u = 2*arb(x.numerator)/x.denominator
    phase = acb(u).exp_pi_i()
    z = acb(0, arb.pi()*u)
    term = (phase-1)/z
    total = term
    for j, coefficient in enumerate((0, 0, -10, 15, -6), 1):
        term = (phase-j*term)/z
        total += coefficient*term
    return 2*total.real


def continuous(x):
    u = 2*arb(x.numerator)/x.denominator
    response = (bump_transform(x-1)+bump_transform(x+1))/2
    return np.array([complex(a*response) for a in subset_sums(acb(u).exp_pi_i(), 2)])


def clipped_coefficient(angle, start, spacing, cap, wheel, mu):
    a, r = angle.numerator, angle.denominator
    if gcd(r, spacing) > 1:
        return 0j
    factor = sum(mu[g]*character(g)/g for g in range(1, cap//r+1)
                 if spacing % g == 0 and gcd(g, wheel) == 1)
    residue = (-a*start*pow(spacing, -1, r)) % r
    return character(r)*factor*np.exp(2j*pi*residue/r)/r


def controls():
    wheel, cap, band, mesh = 24, 35, 6, 3**9
    assert mesh > 2*band*cap**2
    mu = mobius_table(cap)
    k = np.arange(1-mesh, 3*mesh)
    weights = compact(k[:, None]/mesh-np.arange(3)) @ masks(2).T
    weights *= np.cos(2*pi*k[:, None]/mesh)
    stats = Counter()
    worst_integral = worst_off = worst_coefficient = 0.
    for start, step in ((13, 24*25*7), (41, 24*11), (61, 24*13*17)):
        assert gcd(start, step) == 1
        direct = np.zeros(len(k))
        clipped = np.zeros(len(k))
        angles = defaultdict(complex)
        for d in range(1, cap+1):
            if gcd(d, wheel) != 1:
                continue
            period = np.zeros(d, dtype=complex)
            for c in range(d):
                if gcd(c, d) != 1:
                    continue
                period += np.exp(2j*pi*c*np.arange(d)/d)
                angles[Fraction(-c*step, d) % 1] += character(d)*np.exp(2j*pi*(c*start % d)/d)/d
            samples = start+step*k
            direct += character(d)*period.real[samples % d]/d
            multiplier = sum(mu[v]*character(v)/v for v in range(1, cap//d+1)
                             if gcd(v, wheel) == 1)
            clipped += character(d)*multiplier*(samples % d == 0)
        assert max(abs(clipped-direct)) < 1e-10
        stats['Ramanujan sites'] += len(k)
        folded = np.zeros((mesh, 3))
        np.add.at(folded, k % mesh, weights*direct[:, None])
        reference = np.fft.ifft(folded, axis=0)
        occupied = set()
        for angle, coeff in angles.items():
            expected = clipped_coefficient(angle, start, step, cap, wheel, mu)
            worst_coefficient = max(worst_coefficient, abs(coeff-expected))
            assert abs(coeff-expected) < 1e-10
            stats['combined angles'] += 1
            stats['phase reversal detected'] += int(abs(coeff-expected.conjugate()) > .01)
            # Sample both sides of the closest representable frequency.
            for t in (round(mesh*angle)-1, round(mesh*angle)+1):
                assert t % mesh not in occupied
                occupied.add(t % mesh)
                shift = t-mesh*angle
                screen = continuous(shift)
                wave = np.exp(2j*pi*float(shift)*k/mesh)
                finite = wave @ weights/mesh
                error = float(max(abs(finite-screen)))
                assert error < 1e-8
                worst_integral = max(worst_integral, error)
                off = float(max(abs(reference[t % mesh]-expected*screen)))
                worst_off = max(worst_off, off)
                assert off < 1e-6
                stats['near frequencies'] += 1
        assert max(abs(reference[1].real-np.array([3, 2, 2])*angles[Fraction(0)].real/2)) < 1e-6
    print('resonances', dict(stats))
    print('peak numerical errors', 'coefficients', worst_coefficient,
          'integrals', worst_integral, 'one-term fit', worst_off)


def bounds():
    two = arb(2)
    assert 2*two**2100*two**2400 < two**27_682_737
    assert two**11*two**1200*two**27/two**2100 < two**-850
    assert two**23*two**11*two**160/two**600 < two**-400
    assert two**200*two**600*two**-1100 < two**-296
    assert 3*4/two**160 < two**-156
    for bits in (100, 600, 1200):
        assert abs(bump_transform(Fraction(1, 2**bits))-1) < two**-120
    print('analytic marginal and near-zero controls passed')


if __name__ == '__main__':
    with ctx.workprec(8200):
        bounds()
    with ctx.workprec(180):
        mixed_means()
        controls()
