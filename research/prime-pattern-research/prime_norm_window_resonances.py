"""Numerical and arithmetic controls for summing full neighborhoods of rational angles."""

from collections import Counter
from fractions import Fraction
from math import gcd, pi

import numpy as np
from flint import arb, ctx

from prime_norm_window_heat import count_signed
from prime_norm_window_triad import compact, masks
from prime_norm_window_triad_check import character, totient
from prime_norm_window_triad_resonance import continuous, mobius_table


def ramanujan(q, n, mu):
    return sum(d*mu[q//d]*(n % d == 0) for d in range(1, q+1) if q % d == 0)


def mesh_transform(root, start, step, cap):
    """Use exact counts for cap zero, and the finite harmonic series otherwise."""
    mesh = step//root
    k = np.arange(1-root, 3*root)
    n = start+mesh*k
    if cap:
        density = np.zeros(len(k))
        mu = mobius_table(cap)
        for q in range(1, cap+1):
            if gcd(q, step) == 1:
                density += character(q)*ramanujan(q, n, mu)/q
    else:
        histogram = np.array(count_signed(int(n[-1])))
        density = histogram[n]/(2*pi*(1+1/3))
    folded = np.zeros((root, 3))
    taper = np.cos(2*pi*k/root)*density
    for i in range(3):
        np.add.at(folded[:, i], k % root, taper*compact(k/root-i))
    return np.fft.ifft(folded @ masks(2).T, axis=0), masks(2) @ density[root-1::root]


def compare(root, cutoff, width, cap, offset):
    step = 8*root**2
    mesh = step//root
    start = 4*step+offset
    modes, true_centers = mesh_transform(root, start, step, cap)
    assert max(abs(modes.sum(axis=0)-true_centers)) < 1e-8
    groups = np.zeros_like(modes)
    keys = 4*offset*(np.arange(root, dtype=np.int64)**2) % root
    np.add.at(groups, keys, modes)
    occupied = {}
    stats = Counter()
    full = np.zeros((2, 3), dtype=complex)
    finite = np.zeros_like(full)
    predicted = np.zeros_like(full)
    ungrouped = np.zeros_like(full)
    center = np.zeros((2, 3))
    wrong = np.zeros_like(full)
    mu = mobius_table(cutoff)
    sites = start+step*np.arange(3)
    for r in range(1, cutoff+1):
        if gcd(step, r) != 1:
            continue
        wt = np.array([1., character(r)*mu[r]*r/totient(r)])
        center += np.outer([character(r)/r, mu[r]/totient(r)], masks(2) @ ramanujan(r, sites, mu))
        for a in range(r):
            if gcd(a, r) != 1:
                continue
            angle = Fraction(a, r)
            phase = np.exp(-2j*pi*(a*start*pow(mesh, -1, r) % r)/r)
            scale = wt*phase*character(r)/r
            exact = masks(2) @ np.exp(-2j*pi*((root*a*np.arange(3)) % r)/r)
            full += np.outer(scale, exact)
            wrong += np.outer(scale.conjugate(), exact)
            nearest = round(angle*root)
            for h in range(nearest-width, nearest+width+1):
                key = int(keys[h % root])
                if key in occupied:
                    assert (occupied[key]+h) % root == 0
                else:
                    occupied[key] = h
                    predicted += np.outer(wt, groups[key])
                    stats['whole groups'] += 1
                    stats['nonunit groups'] += int(key % 3 == 0)
                finite += np.outer(scale, continuous(h-angle*root))
                ungrouped += np.outer(wt, modes[h % root])
                stats['neighbor frequencies'] += 1
    mismatch = float(np.max(abs(full-center)))
    assert mismatch < 1e-10
    reversal = float(np.max(abs(wrong-center)))
    if cutoff == 5 and start % 5 == 0:
        assert reversal < 1e-10
    else:
        assert reversal > .01
    leakage = float(np.max(abs(finite-full)))
    discrepancy = float(np.max(abs(predicted-finite)))
    if cap:
        assert discrepancy < .001
    print('mesh', root, 'cap', cap, 'band', width, dict(stats))
    print('numerator error', mismatch, 'reversal effect', reversal, 'finite width cost', leakage,
          'group error vs finite prediction', discrepancy,
          'lift correction', float(np.max(abs(predicted-ungrouped))),
          'center residual', float(np.max(abs(predicted[0]-true_centers))))


def checks():
    two = arb(2)
    b, width, cut = 850, 970, 6800
    size = 2*b+width+2
    assert size == 2672
    assert 3*b+2*width+4 < 55_365_474
    assert 55_365_474-2*(b+width+1) > 55_360_000
    assert (1+6800*two.log())*two**11 < two**24
    assert -3300+48+100+size < -470
    assert 70+size-cut < -4000
    assert 2*cut+size+60-27_682_737 < -5000
    assert size+2*cut+2*b+64-27_682_737 < -5000
    assert size+36-cut//2 < -680
    assert b+60-2*width < -1000
    assert 67*2*two**(160-420) < two**-250
    # Lower and upper trial bands for the independent residual witness.
    assert arb('.69')*(arb(3000)/850).log()-arb('.005') > arb('.86')
    assert 3000+240+44+6-3576 < -275
    assert arb('7.9999334')**2*arb('.86') > 54
    print('physical margins checked')


if __name__ == '__main__':
    with ctx.workprec(180):
        checks()
        compare(3**11, 11, 2, 35, 13)
        compare(3**11, 11, 4, 35, 13)
        compare(81, 5, 1, 0, 13)
        compare(81, 5, 1, 0, 7)
