"""Group squared radii by ternary residue and compare with the full spatial torus."""

from collections import Counter
from math import gcd, isqrt, log, pi

import numpy as np

from prime_norm_window_heat import count_signed
from prime_norm_window_turns import positive, proof, trial


def masks(degree):
    addresses = np.arange(1, 1 << degree)
    return np.array([np.ones_like(addresses), *[(addresses >> j) & 1 for j in range(degree)]])


def compact(x):
    z = np.minimum(abs(x), 1.)
    return (1-z)**3*(1+3*z+6*z*z)


def profiles(n, start, step, degree, signed):
    slots = start+step*np.arange((1 << degree)-1)
    x = (n[:, None]-slots)/step
    if signed:
        return compact(x)*np.cos(2*pi*x)
    length = 4 << degree
    reduced = (x+length/2) % length-length/2
    return np.exp(-32*log(2)*x/length)*(np.sinc(reduced)/np.sinc(reduced/length))**2


def full_torus(start, step, root, degree, signed):
    """Project actual Fourier pairs without constructing any alias classes."""
    indices = np.arange(step)
    norm = (indices[:, None]**2+indices**2) % step
    circles = np.fft.fft2(norm == start % step)
    residues = (norm % root).ravel()
    period = step*(4 << degree)
    cutoff = (period if signed else 4*period)-1
    x, y = [], []
    for i in range(-isqrt(cutoff), isqrt(cutoff)+1):
        end = isqrt(cutoff-i*i)
        y.extend(range(-end, end+1))
        x.extend([i]*(2*end+1))
    x, y = np.array(x), np.array(y)
    cells = (x % step)*step+(y % step)
    weights = profiles(x*x+y*y, start, step, degree, signed) @ masks(degree).T
    grouped = []
    zero = []
    for column in weights.T:
        spatial = np.bincount(cells, column, minlength=step**2).reshape(step, step)
        product = np.fft.fft2(spatial)*circles.conj()/step**2
        assert np.max(abs(product.imag)) < 1e-8
        grouped.append(np.bincount(residues, product.real.ravel(), minlength=root))
        zero.append(product[0, 0].real)
    return np.array(grouped), np.array(zero)


def project(signed_counts, start, step, root, degree, signed):
    """Evaluate all modes together by one folded transform along the coarse mesh."""
    mesh = step//root
    n = np.arange(start % mesh, len(signed_counts), mesh)
    k = (n-start)//mesh
    weights = profiles(n, start, step, degree, signed) @ masks(degree).T
    folded = np.zeros((root, degree+1))
    np.add.at(folded, k % root, weights*signed_counts[n, None])
    characters = np.fft.ifft(folded, axis=0)
    groups = np.zeros_like(characters)
    np.add.at(groups, (4*start*np.arange(root)**2) % root, characters)
    assert np.max(abs(groups.imag)) < 1e-8
    return groups.real.T, folded


def direct_lifts(folded, start):
    """Sum whole lifts of a root modulo a power of three before the cosine."""
    root, size = folded.shape
    result = np.zeros((size, root))
    divisor = 1
    while divisor**2 < root:
        order = root//divisor**2
        for u in range(1, (order+1)//2):
            if u % 3:
                wave = np.cos((2*pi*u/order)*np.arange(root//divisor))
                result[:, 4*start*(divisor*u)**2 % root] = (
                    wave @ folded[::divisor]*(2*divisor/root))
        divisor *= 3
    result[:, 0] = folded[::root//divisor].sum(axis=0)/divisor
    return result


def transforms():
    # At residue nine modulo 27 the six roots force k=3k'. On the
    # reduced mesh of size nine, k'=1 has frequency three, not one.
    spike = np.zeros((27, 1))
    spike[3] = 1
    coarse = np.fft.ifft(spike[::3, 0])
    value = direct_lifts(spike, 1)[0, 9]
    assert abs(value+1/9) < 1e-12
    assert abs(value-2*coarse[3].real) < 1e-12
    assert abs(value-2*coarse[1].real) > .25
    stats = Counter()
    worst = 0.
    for root, step, offset in ((3, 72, 13), (9, 162, 5), (9, 648, 13), (27, 729, 13)):
        start = 4*step+offset
        degree = 2
        period = step*(4 << degree)
        histogram = np.array(count_signed(4*period-1))
        sites = start+step*np.arange(3)
        expected = masks(degree) @ histogram[sites]
        for signed in (False, True):
            exact, zero = full_torus(start, step, root, degree, signed)
            predicted, folded = project(histogram, start, step, root, degree, signed)
            collapsed = direct_lifts(folded, start)
            error = max(np.max(abs(exact-predicted)), np.max(abs(exact-collapsed)))
            assert error < 1e-7
            worst = max(worst, float(error))
            assert np.max(abs(exact.sum(axis=1)-expected)) < 1e-6
            stats['projected totals'] += exact.size
            reversed_groups = predicted[:, (-np.arange(root)) % root]
            stats['reversed classes'] += int(np.max(abs(exact-reversed_groups)) > .1)
            stats['nonunit omission'] += int(max(abs(exact[:, ::3].sum(axis=1))) > .01)
            stats['origin omission'] += int(max(abs(zero)) > .01)
            divisor = 1
            while divisor <= root:
                kept = np.arange(root) % gcd(divisor**2, root) == 0
                if divisor**2 <= root:
                    coarse = folded[::root//divisor].sum(axis=0)/divisor
                    assert max(abs(predicted[:, kept].sum(axis=1)-coarse)) < 1e-7
                    stats['valuation totals'] += len(coarse)
                divisor *= 3
        choice = masks(degree)
        for shift in range(root):
            x = np.arange(16)[:, None]+shift/root-np.arange(16)
            cardinal = (np.sinc(x)/np.sinc(x/16))**2
            singular = np.linalg.svd(cardinal, compute_uv=False)
            expected_floor = abs(np.cos(pi*shift/root))
            assert abs(min(singular)-expected_floor) < 1e-10
            assert np.linalg.matrix_rank(cardinal[:, :3] @ choice.T) == 3
            stats['invertible shifts'] += 1
    print('projections', dict(stats), 'peak error', worst)


def panels():
    unit = 4536
    start = 3565+4*unit
    size = 21
    root = 9
    histogram = np.array(count_signed(start+(size+4)*unit))
    answers = [positive(start+i*unit, 4) for i in range(size)]
    cases = {}
    stats = Counter()
    for degree in (1, 2, 3):
        stride = 8 >> degree
        width = (1 << degree)-1
        choices = []
        for first in range(size-(width-1)*stride):
            groups, _ = project(histogram, start+first*unit, stride*unit, root, degree, True)
            values = groups.sum(axis=1)
            marks = answers[first:first+width*stride:stride]
            expected = np.array([sum(marks), *[
                sum(mark for address, mark in enumerate(marks, 1) if address >> bit & 1)
                for bit in range(degree)]])
            assert max(abs(values-8*expected)) < 1e-8
            stats['mask totals'] += len(values)
            stats['miss without nonunits'] += int(max(abs(groups[:, ::3].sum(axis=1))) >= .25)
            flag, *bits = [round(v/8) % 2 for v in values]
            address = sum(v << i for i, v in enumerate(bits))
            choices.append((flag, None if address == 0 else first+stride*(address-1)))
        cases[degree] = choices
    checks = {}
    for a in cases[3]:
        for b in cases[2]:
            for c in cases[1]:
                _, index = a if a[0] else b if b[0] else c
                if index is None:
                    stats['empty'] += 1
                    continue
                n = start+index*unit
                if n not in checks:
                    checks[n] = proof(n, 4)
                    assert checks[n] == trial(n)
                stats['accept' if checks[n] else 'reject'] += 1
    stats['distinct proof checks'] = len(checks)
    print('selection', dict(stats))


if __name__ == '__main__':
    transforms()
    panels()
