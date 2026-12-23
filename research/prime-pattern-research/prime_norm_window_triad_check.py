"""Check the compact weights, clipped pair congruences and physical moment constants."""

from collections import Counter
from math import gcd, isqrt, lcm, pi

import numpy as np
from flint import arb, ctx

from prime_norm_window_heat import count_signed
from prime_norm_window_triad import compact, masks
from prime_norm_window_turns import H, WIDTHS


def character(d):
    return 0 if d % 2 == 0 else 1 if d % 4 == 1 else -1


def totient(d):
    return sum(gcd(j, d) == 1 for j in range(d))


def divisor_checks():
    weights = [1]*50001
    tau = [0]*len(weights)
    small = [0]*len(weights)
    signed = [0]*len(weights)
    for d in range(1, len(weights)):
        if d > 1:
            p = next((p for p in range(2, isqrt(d)+1) if d % p == 0), d)
            weights[d] = 5*weights[d//p]
        for n in range(d, len(weights), d):
            tau[n] += 1
            if d*d <= n:
                small[n] += weights[d]
                signed[n] += character(d)
    full = count_signed(len(weights)-1)
    labels = 0
    for n in range(1, len(weights)):
        assert tau[n]**2 <= 16*small[n]
        if n % 8 == 5:
            assert full[n] == 8*signed[n]
            labels += 1
    print('short divisors', len(weights)-1, 'clipped character counts', labels)


def pair_checks():
    """Use complete pairs of input residues, followed by genuinely clipped endpoints."""
    stats = Counter()
    r, z, m0 = 9, 7, 24
    allowed = [d for d in range(1, 22, 2) if gcd(d, m0*r*z) == 1]
    for k, other in ((-1, 4), (0, 5), (1, 12), (3, 16), (1, 18), (0, 19)):
        for d in allowed:
            for e in allowed:
                period = lcm(d, e)
                x, y = np.ogrid[:period, :period]
                a = 13+m0*(r*x+k*(1+z*y))
                b = 13+m0*(r*x+other*(1+z*y))
                hits = (a % d == 0) & (b % e == 0)
                common = gcd(d, e, k-other)
                assert hits.sum()*d*e == period**2*common
                assert sum(totient(t) for t in range(1, common+1) if common % t == 0) == common
                stats['complete pairs'] += 1
                stats['incorrect product'] += int(hits.sum()*d*e != period**2)
                longest = max(d, e)
                v, w = np.ogrid[-longest:longest+1, -longest:longest+1]
                lattice = ((r*v+k*z*w) % d == 0) & ((r*v+other*z*w) % e == 0)
                norm = np.maximum(abs(v), abs(w))
                shortest = np.min(norm[lattice & (norm > 0)])
                x, y = np.ogrid[:53, :19]
                a = 13+m0*(r*x+k*(1+z*y))
                b = 13+m0*(r*x+other*(1+z*y))
                available = (a > d*d) & (b > e*e)
                actual = np.count_nonzero(available & (a % d == 0) & (b % e == 0))
                predicted = available.sum()*common/(d*e)
                assert abs(actual-predicted) <= 32*(1+53/shortest)
                stats['clipped pairs'] += 1
                stats['active clips'] += int(not available.all())
    print('pair controls', dict(stats))


def main_term():
    """Compare a truncated two-variable average with its divisor-diagonal expansion."""
    wheel = 24
    r = 9
    cap = 31
    ds = [d for d in range(1, cap+1) if gcd(d, wheel) == 1]
    terms = np.array([character(d)/d for d in ds])
    worst = 0.
    comparisons = 0
    for mode in (0, 1, 2, 5):
        for mask in masks(3):
            k = np.arange(1-r, len(mask)*r)
            values = compact(k[:, None]/r-np.arange(len(mask))) @ mask
            values *= np.cos(2*pi*k/r)
            assert abs(sum(values)) < 1e-12
            wave = values*np.exp(2j*pi*mode*k/r)
            signed = 0.
            for h in range(1, len(k)):
                matrix = np.array([[gcd(d, e, h) for e in ds] for d in ds])
                signed += 2*np.vdot(wave[h:], wave[:-h]).real*(terms @ matrix @ terms)
            separated = 0.
            for q in ds:
                blocks = np.array([wave[j::q].sum() for j in range(q)])
                tail = sum(character(d)/d for d in ds if d*q <= cap)
                energy = np.vdot(blocks, blocks).real-np.vdot(wave, wave).real
                separated += energy*totient(q)*tail**2/q**2
            worst = max(worst, abs(signed-separated))
            assert abs(signed-separated) < 1e-9
            comparisons += 1
    print('separated main terms', comparisons, 'peak error', float(worst))


def mesh_series():
    """Small-scale averages over varying placements and slopes. No independence assumption."""
    wheel = 8*3**5
    starts = 13+wheel*(480+np.arange(64))
    spacing = wheel*(43+21*np.arange(12))
    histogram = np.asarray(count_signed(int(starts[-1]+4*spacing[-1])))
    for mesh in (3, 9, 27, 81):
        k = np.arange(1-mesh, 3*mesh)
        weight = compact(k[:, None]/mesh-np.arange(3)).sum(axis=1)
        weight *= np.cos(2*pi*k/mesh)
        assert abs(weight.sum()) < 1e-10 and max(abs(weight)) < 1.001
        samples = np.array([histogram[starts[:, None]+k*(s//mesh)] @ weight/mesh
                            for s in spacing])
        print('mesh', mesh, 'rms', float(np.mean(samples**2)**.5),
              'at least 1/4', int(np.sum(abs(samples) >= .25)), 'of', samples.size)


def budgets():
    two = arb(2)
    ln2 = two.log()
    x = (arb(5).log()/(-3)).exp()
    assert (1+x)**3 < 4 and (1+x+x*x)**3 < 9 and (1-x)**-3 < 16
    assert H == 332_192_840 and sum(WIDTHS) == 2**23-3
    assert 1+32*166_096_424*ln2 < two**32
    assert (1+two**-3576)*(arb(1)/32+two**-19).exp() < 2
    assert 8*(arb(1)/3+(25*ln2+1)/4).exp() < two**11
    s = 34_931_725
    root_bits = s*arb(3).log()/ln2
    assert 55_365_474 < root_bits < 55_365_475
    assert (1+166_096_424*ln2) < two**27
    assert 180+166_096_424+66+11-166_100_000 < -3300
    assert 2*55_366_000+1 < 110_732_100
    assert 55_366_000+110_732_100//4+2055 < 166_096_424
    assert 25+55_365_475+2**24-166_096_402 < -90_000_000
    assert 67*64*(arb(3)/2*two**112/arb(3)**120+s*two**-3000) < two**-65
    assert 67*64*two**2000*4*two**-2999 < two**-980
    assert 4*two**2000 < arb(3)**s
    assert 16_226_733*320*10**9*8 < two**67
    print('mesh omission <2^-65, simultaneous band <2^-980')


if __name__ == '__main__':
    with ctx.workprec(120):
        budgets()
    divisor_checks()
    pair_checks()
    main_term()
    mesh_series()
