"""Enclose the shared wheel constant and test two alternative interpolation profiles."""

from collections import Counter
from math import isqrt, pi

import numpy as np
from flint import arb, ctx

from prime_norm_window_heat import count_signed
from prime_norm_window_triad import compact, masks


def wheel_density():
    limit = 2**25
    scale = 2**56
    grid = np.ones(limit//2, dtype=bool)
    grid[0] = False
    for i in range(1, isqrt(limit)//2+1):
        if grid[i]:
            p = 2*i+1
            grid[p*p//2::p] = False
    exact = arb(1)
    for i in np.flatnonzero(grid[:2**13]):
        p = 2*int(i)+1
        exact *= 1+(1 if p % 4 == 3 else -1)/arb(p)
    # Sum two log terms by integer floors, then bound both floors and the series tail.
    cutoff = 2**14
    fixed = 0
    for lo in range(cutoff//2, len(grid), 2**18):
        p = 2*(lo+np.flatnonzero(grid[lo:lo+2**18]))+1
        sign = (p % 4)-2
        fixed += int(np.sum(sign*(scale//p)-scale//(2*p*p)))
    count = int(grid.sum())
    assert count == 2_063_688
    error = arb(2*count)/scale+arb(1)/cutoff**2
    log_tail = arb(fixed)/scale
    lower = 2*arb.pi()*exact*(log_tail-error).exp()
    upper = 2*arb.pi()*exact*(log_tail+error).exp()
    assert lower > arb('7.9999334') and upper < arb('7.9999336')
    print('odd wheel primes', count, 'local density bracket', float(lower), float(upper))
    return lower, upper


def bounds():
    lower, upper = wheel_density()
    two = arb(2)
    c_lower = lower*(1-two**-16)
    c_upper = upper*(two**-16).exp()
    density_error = max(8-c_lower, c_upper-8)
    count = 2**19
    anchor = density_error*8+arb(8)/count
    rational = 2*c_upper*8*(1+arb(count).log())/two**25
    assert anchor+two**-290 < arb(1)/640 and rational < arb(1)/640
    assert arb(128)/640 < arb(1)/4
    assert 3*(two**-9+two**-24)+two**-150 < arb('.006')
    assert 67*34_931_725*two**152/arb(3)**160 < two**-69
    print('unit-angle error', float(anchor), 'rational-angle cap', float(rational))


def profiles():
    stats = Counter()
    step = 8*3**6
    start = 3*step+13
    histogram = np.array(count_signed(7*step))
    for mesh in (9, 27, 81, 243, 729):
        k = np.arange(1-mesh, 3*mesh)
        shape = compact(k[:, None]/mesh-np.arange(3)) @ masks(2).T
        sites = histogram[start+k*(step//mesh)]
        target = masks(2) @ histogram[start+step*np.arange(3)]
        for width in (1, 3, 9):
            phase = 2*pi*k/mesh
            trig = np.cos(phase[:, None]*np.arange(1, width+1)).mean(axis=1)
            small = np.arange((mesh+1)//2)
            folded = np.bincount(k % mesh, weights=trig*shape[:, 0], minlength=mesh)
            actual = np.fft.ifft(folded)[small]
            expected = np.zeros(len(small))
            for sign in (-1, 1):
                for a in range(1, width+1):
                    h = sign*a % mesh
                    if h < len(small):
                        expected[h] += 3/(2*width)
            assert np.max(abs(actual-expected)) < 1e-10
            stats['cosine frequencies'] += len(small)
            reduced = ((k+mesh//2) % mesh-mesh//2)/mesh
            fejer = (np.sinc(width*reduced)/np.sinc(reduced))**2
            for taper in (trig, fejer):
                column = np.zeros((mesh, 3))
                np.add.at(column, k % mesh, (taper*sites)[:, None]*shape)
                modes = np.fft.ifft(column, axis=0)
                grouped = np.zeros_like(modes)
                np.add.at(grouped, 4*start*np.arange(mesh)**2 % mesh, modes)
                assert max(abs(grouped.sum(axis=0)-target)) < 1e-8
                stats['preserved masks'] += 3
            assert np.max(abs(modes)-modes[0].real) < 1e-9
            corrected = width*modes[::width].sum(axis=0)
            assert max(abs(corrected-target)) < 1e-8
            stats['corrected masks'] += 3
            if width**2 <= mesh:
                assert max(abs(width*grouped[::width**2].sum(axis=0)-target)) < 1e-8
                stats['corrected radius projections'] += 3
            if width > 1:
                stats['missing amplitude'] += int(max(abs(corrected/width-target)) > .25)
    print('tapers', dict(stats))


if __name__ == '__main__':
    with ctx.workprec(120):
        bounds()
    profiles()
