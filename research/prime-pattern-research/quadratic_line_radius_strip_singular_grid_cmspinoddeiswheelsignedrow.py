"""Exact cyclic-row checks using the difference of two tangent bins."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear import forms, lift, linear, prediction
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import levels


def chi(value):
    return (0, 1, 0, 1, 0, -1, 0, -1)[value % 8]


def trace(v, x, q):
    if v % (q//8):
        return 0
    return chi(x*(v//(q//8)))


def rows(z):
    u, v, c, d = z
    return (v-u, u+v, 3*(c-d), -3*(c+d)), (u, v, 3*c, 3*d)


def solutions(base, n, c, w, gap=0):
    step = lift(base, n+2, c, w, "address", 0, gap)
    return tuple(t+4*v for t, v in zip(base, step, strict=True))


def response(base, n, points, high):
    """Aggregate centers. At high=True perform the exact linear sum of each high coset."""
    q = 1 << n
    x, y = (v//2 % (4*q) for v in forms(base))
    r = n//2 if high else n
    width = 1 << r
    c, w = np.indices((width, width), dtype=np.int64).reshape(2, -1)
    centers = solutions(base, n, c, w)
    mat_a, mat_b = rows(centers)
    gradient = x*np.array(mat_a)-2*y*np.array(mat_b)
    origin = np.array(centers)
    baseline = (gradient*origin).sum(axis=0)
    if high:
        # Two exact kernel vectors after clearing the same odd determinant.
        a, b = mat_a, mat_b
        det = a[0]*b[1]-a[1]*b[0]
        tangents = []
        for index in (2, 3):
            left = a[1]*b[index]-a[index]*b[1]
            right = a[index]*b[0]-a[0]*b[index]
            z = left, right, det*(index == 2), det*(index == 3)
            da, db = rows(z)
            grad = x*np.array(da)-2*y*np.array(db)
            tangents.append((grad, (grad*origin).sum(axis=0)))
    out = np.zeros((len(points), q), dtype=np.int64)
    for first in range(0, len(points), 16):
        block = points[first:first+16]
        address = ((block@gradient-baseline)//4) % q
        if high:
            active = np.ones(address.shape, dtype=bool)
            for grad, bias in tangents:
                active &= (block@grad-bias) % (q//width) == 0
        for i, row in enumerate(address):
            keep = row[active[i]] if high else row
            out[first+i] = np.bincount(keep, minlength=q)*(q//width)**2
    return out


def controls():
    stats = Counter()
    for n in range(5, 10):
        q = 1 << n
        v = np.arange(q)
        for eps, delta in product((0, 1), repeat=2):
            base = 1, 2*eps, 1, 2*delta
            x, y = (z//2 for z in forms(base))
            c, w = (v*7+2) % q, (v*3+1) % q
            points = np.array(solutions(base, n, c, w, v)).T
            xx, yy = forms(points.T)
            assert not np.any((xx//2-x-4*v) % (4*q))
            assert not np.any((yy//2-y) % (4*q))
            hist = response(base, n, points, True)
            signed = hist-np.roll(hist, q//2, axis=1)
            if n <= 7:
                full = response(base, n, points, False)
                assert np.array_equal(full-np.roll(full, q//2, axis=1), signed)
                target = np.array([prediction(x, i, n+2) for i in v])
                assert np.array_equal(full[:, 0], 4*q*target)
                stats["direct histogram cells"] += full.size
                stats["unsubtracted errors"] += int(np.count_nonzero(target % 2 != signed[:, 0]//(8*q) % 2))
            assert not np.any(signed % (8*q))
            raw = signed//(8*q)
            expected = np.array([trace(i, x, q) for i in v])
            assert np.array_equal(raw[:, 0], expected)
            stats["point traces"] += q
            stats["early parity"] += int(np.count_nonzero(expected % 2))
            for shift in range(q):
                result = raw[:, x*shift % q]
                want = np.roll(expected, shift)
                if shift % (1 << ((n+1)//2)) == 0 and n >= 6:
                    assert np.array_equal(result, want)
                    stats["translated"] += q
                    stats["wrong unit"] += int(np.count_nonzero(raw[:, shift] != want))
                elif shift % (1 << ((n-1)//2)) == 0 and n >= 6:
                    stats["one bit earlier"] += int(np.count_nonzero(result != want))
            for sign in (-1, 1):
                centered = np.roll(expected, sign*q//8)
                assert np.array_equal(centered % 2, (v % (q//4) == 0))
                stats["missing half shift"] += int(np.count_nonzero(expected % 2 != centered % 2))
            # Verify a short odd ring with the untouched integer numerator.
            for bits in (5, 18, 34):
                mod = (1 << bits)-1
                recovered = (signed[:, 0] % mod)*pow(8*q, -1, mod) % mod
                assert np.array_equal(recovered, expected % mod)
                stats["odd word"] += q
    print("Center controls", dict(stats))


def multiply(series, residue, weight, bound):
    """One unary factor. Keep the four linear coordinates separate for later evaluation."""
    result = []
    radius = isqrt(bound//weight)
    for z in range(residue-4*((radius+residue)//4), radius+1, 4):
        for degree, point in series:
            height = degree+weight*z*z
            if height <= bound:
                result.append((height, point+(z,)))
    return result


def unary():
    stats = Counter()
    # A single complete linear mask and a small geometric slot mask.
    for n, height in ((6, 10), (7, 14), (8, 26), (9, 38), (10, 50)):
        q = 1 << n
        reference = coefficients(factor(height//2-1), height)[0]
        for eps, delta in product((0, 1), repeat=2):
            base = 1, 2*eps, 1, 2*delta
            if (forms(base)[1]//2-height) % 4:
                continue
            terms = [(0, ())]
            for residue, weight in zip(base, (1, 1, 3, 3), strict=True):
                terms = multiply(terms, residue, weight, 2*height)
            points = [point for total, point in terms if total == 2*height]
            if not points:
                continue
            # Extend the first point at its outputs, including its true physical height.
            seed = points[0]
            x = forms(seed)[0]//2
            hist = response(seed, n, np.array(points), True)
            signed = (hist-np.roll(hist, q//2, axis=1)).sum(axis=0)
            stats["height inputs"] += len(points)
            partial = Counter((forms(point)[0]//2-1)//4 for point in points)
            reference.subtract(partial)
            # Independently multiply the four unary series at one actual center.
            test = solutions(seed, n, 3, 5)
            ax, by = rows(test)
            poly = Counter({(0, 0): 1})
            for a, b, residue, weight in zip(ax, by, test, (1, 1, 3, 3), strict=True):
                grad = x*a-2*height*b
                radius = isqrt(2*height//weight)
                new = Counter()
                for z in range(residue-4*((radius+residue)//4), radius+1, 4):
                    for (degree, label), count in poly.items():
                        total = degree+weight*z*z
                        if total <= 2*height:
                            new[total, (label+grad*((z-residue)//4)) % q] += count
                poly = new
            actual = Counter()
            for point in points:
                step = tuple((a-b)//4 for a, b in zip(point, test, strict=True))
                dx, dy = linear(test, step)
                actual[(x*dx-2*height*dy) % q] += 1
            assert all(poly[2*height, i] == actual[i] for i in range(q))
            stats["unary cells"] += q
            order = (n+1)//2
            for step in (1 << order, 3 << order, 5 << order):
                slots = [0]
                for power in range(n-order-2):
                    slots += [value+(step << power) for value in slots]
                assert slots == list(range(0, step*len(slots), step))
                for first in (-len(slots)//2, 0, 1):
                    shifts = [t+step*first-q//8 for t in slots]
                    raw = sum(int(signed[x*t % q]) for t in shifts)
                    desired = sum(mult*trace(e-(x-1)//4-t, x, q)
                                  for t in shifts for e, mult in partial.items())
                    assert raw == 8*q*desired
                    stats["geometric comparisons"] += 1
        assert not any(reference.values())
    print("Unary controls", dict(stats))


def miniature(wheel, k, d, s):
    scale = wheel << k
    steps = 1 << s
    spacing = scale//(4*steps)
    q = 4*(1 << (scale-1).bit_length())
    source = factor(scale//2-1)
    stats = Counter()
    for y in range(2*up(175*scale, 2048), scale, 2):
        if y % 3 == 0:
            continue
        line = coefficients(source, y)[0]
        for x0 in range(1, 4*spacing, 4):
            norm = 2*y*y-x0*x0
            if (norm+1) % (2 << d) != 1 << d or gcd(norm, wheel) != 1:
                continue
            stats["starts"] += 1
            b = (x0-1)//4
            direct = levels([i for i in range(-2*steps, 2*steps) if line[b+i*spacing] % 2], 4*steps)
            # Evaluate the closed signed kernel at every representable address.
            # The short-depth wheels use independently shifted centers for each slot.
            projected = []
            residues = Counter()
            for v, count in line.items():
                residues[(v-b) % (q//4)] += count
            for i in range(-2*steps, 2*steps):
                offset = i*spacing-q//8
                star = x0+4*offset
                amount = residues[(offset+q//8) % (q//4)]
                if amount:
                    assert amount == line[b+i*spacing]
                    assert trace(i*spacing-offset, star, q) == chi(star)
                    projected.extend([i]*amount)
                    stats["negative"] += i < 0
                stats["slot checks"] += 1
            actual = levels(projected, 4*steps)
            assert actual == direct
            stats["nodes"] += len(actual)
            stats["odd roots"] += actual[-1]
    return stats


def prices():
    for width, rows_count, upper, signed in ((34, 386, 72322, False), (35, 386, 72322, True),
                                             (38, 2471, 90000, True)):
        limit = 1 << (width-1) if signed else (1 << width)-1
        risk = Fraction(rows_count*upper, limit)
        assert risk < Fraction(1, 500)
        print("Bits, signed, risk", width, signed, float(risk))


if __name__ == "__main__":
    controls()
    unary()
    all_stats = Counter()
    for shape in ((1, 7, 3, 2), (5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        all_stats.update(miniature(*shape))
    print("Full trees", dict(all_stats))
    prices()
