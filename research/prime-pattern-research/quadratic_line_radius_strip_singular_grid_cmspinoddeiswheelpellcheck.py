"""Unit transport, clipped rank comparisons and an independent tilted-line census."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor, signed_half
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask import windows
from quadratic_line_radius_strip_singular_grid_cmspintail import factors


def valuation(t):
    assert t
    return (t & -t).bit_length()-1


def move(x, y, sign):
    return 4*sign*y-3*x, 3*y-2*sign*x


def center(x, y):
    while abs(x) > y:
        x, y = move(x, y, 1 if x > 0 else -1)
    return x, y


def companion(x, y, size, r):
    # Cross the central axis before choosing the next admissible height.
    sign = 1 if x > 0 else -1
    a, b = 1, 0
    for j in range(1, size.bit_length()+3):
        a, b = 3*a+4*b, 2*a+3*b
        if 2*b*y > a*abs(x) and a*y-b*abs(x) >= r*size:
            return (-1)**j*(a*x-2*sign*b*y), a*y-sign*b*x, -sign*j
    raise AssertionError((x, y))


@lru_cache(None)
def weight(x, y):
    return signed_half(x, y)


def nodes(arr, low, high, stats):
    if high <= low:
        return
    left = sum(z[0] for z in arr[low:high])
    right = sum(z[1] for z in arr[low:high])
    assert left == right
    stats["rank nodes"] += 1
    stats["noncentral omitted"] += (left ^ sum(z[2] for z in arr[low:high])) & 1
    stats["paired globally"] += (left ^ sum(z[3] for z in arr[low:high])) & 1
    if high-low > 1:
        mid = (low+high)//2
        nodes(arr, low, mid, stats)
        nodes(arr, mid, high, stats)


def orbit(wheel, q, r):
    stride = 16*wheel
    size = q*stride
    table = factor(size//2)
    stats = Counter()
    by_center = defaultdict(list)
    for y in range(2, size, 2):
        if y < r*size or y % 3 == 0:
            continue
        line = coefficients(table, y)[0]
        cuts = windows(y, size, r)
        for x0 in range(1, stride, 4):
            if (2*y*y-x0*x0) % 16 != 7 or gcd(2*y*y-x0*x0, wheel) != 1:
                continue
            row = []
            images = {y: 0}
            for i in range(-2*q, 2*q):
                x = x0+i*stride
                n = 2*y*y-x*x
                if x % 3 == 0 or n <= 0:
                    continue
                if 3*abs(x) > 4*y and 2*abs(x) == 3*y-r*size:
                    stats["strict boundary"] += 1
                    stats["strict changed"] += line[(x-1)//4] % 2
                    assert not any(lo <= x <= hi for lo, hi, _ in cuts)
                if not any(lo <= x <= hi for lo, hi, _ in cuts):
                    continue
                z = center(x, y)
                direct = line[(x-1)//4]
                assert direct == weight(*z)
                assert z[0] % 4 == 1 and abs(z[0]) < z[1]
                by_center[z].append((x, y))
                paired = 9*n < 2*size*size
                row.append((direct, weight(*z), direct*int(abs(x) < y), direct*int(not paired)))
                stats["slots"] += 1
                stats["common"] += gcd(x, y) > 1
                if not paired:
                    continue
                xx, yy, j = companion(x, y, size, r)
                assert (xx, yy) != (x, y) and center(xx, yy) == z
                assert companion(xx, yy, size, r)[:2] == (x, y)
                assert xx % 4 == 1 and yy % 2 == 0 and xx % 3 and yy % 3
                assert weight(xx, yy) == direct
                assert any(lo <= xx <= hi for lo, hi, _ in windows(yy, size, r))
                assert yy not in images
                for target, k in images.items():
                    if j != k and 1+valuation(j-k) < valuation(stride):
                        assert valuation(yy-target) == 1+valuation(j-k)
                        stats["valuations"] += 1
                images[yy] = j
                stats["companions"] += 1
                stats["wrong orientation"] += j % 2 and direct % 2
            nodes(row, 0, len(row), stats)
    for (x, y), entries in by_center.items():
        assert len(entries) == 1+int(9*(2*y*y-x*x) < 2*size*size)
    return stats


def classify(w):
    odd = [(p, e) for p, e in factors(w) if e % 2]
    return len(odd) == 1 and odd[0][0] % 24 in (5, 7, 11, 19) and odd[0][1] % 4 == 1


def diagonal():
    limit = 256
    series = factor(2*limit)
    lines = {y: coefficients(series, y)[0] for y in range(2, 2*limit, 2)}
    stats = Counter()
    binary = Counter()
    for a in range(1, 65, 2):
        for b in range(1, 65, 2):
            for value in (a*a+2*b*b, a*a+6*b*b, 2*a*a+3*b*b):
                if value <= 4096:
                    binary[value] += 1
    for w in range(1, 4097, 2):
        if w % 3:
            assert binary[w] % 2 == classify(w), w
            stats["binary"] += 1
    odds = range(1, isqrt(2*limit)+1, 2)
    triple = Counter()
    for u, v, z in product(odds, repeat=3):
        triple[1, 2*u*u+v*v+3*z*z] += 1
        triple[-1, u*u+3*v*v+6*z*z] += 1
    refined = Counter()
    forms = Counter()
    for u, v in product(range(1, 65, 2), repeat=2):
        forms[7, 4*u*u+3*v*v] += 1
        forms[1, u*u+8*v*v] += 1
        forms[1, u*u+24*v*v] += 1
    for w in range(7, 4097, 8):
        if w % 3:
            stats["binary 7 discrepancy"] += forms[7, w] % 2 != classify(w)
    for u, v, j, k in product(odds, repeat=4):
        refined[1, 4*u*u+v*v+6*j*j+3*k*k] += 1
        refined[-1, 2*u*u+v*v+12*j*j+3*k*k] += 1
    for w in range(1, limit, 2):
        e = 1 if w % 4 == 3 else -1
        total = small = high = selected = 0
        for beta in range(1, isqrt(w*w//2)+1, 2):
            x, y = e*(w-2*beta), w-beta
            xx, yy = move(x, y, e)
            assert yy == w+beta
            count = lines[y][(x-1)//4]
            assert count == lines[yy][(xx-1)//4]
            n = w*w-2*beta*beta
            total += count
            selected += count*((beta*beta//8 % 2) == (e == 1))
            small += count*(n % 16 == 7)
            high += count*(n % 64 == 31)
            stats["full half-line"] += 1
        assert total % 2 == triple[e, 2*w] % 2
        stats["refined discrepancy"] += selected % 2 != refined[e, 2*w] % 2
        if w % 3:
            assert total % 2 == classify(w)
            if w % 8 in (1, 7):
                stats["forms discrepancy"] += selected % 2 != forms[w % 8, w] % 2
                stats["forms"] += 1
        stats["mod16 changes"] += (total ^ small) & 1
        stats["mod64 changes"] += (total ^ high) & 1
    print("Diagonal", dict(stats))


def transport():
    stats = Counter()
    for y in range(2, 44, 2):
        if not y % 3:
            continue
        for x in range(-59, 61, 4):
            n = 2*y*y-x*x
            if n <= 0 or n % 17 == 0 or x % 3 == 0:
                continue
            xx, yy = 19*x-12*y, 19*y-6*x
            assert 2*yy*yy-xx*xx == 17**2*n
            assert weight(-xx, yy) == weight(x, y)
            stats["nonunit"] += 1
    for d in (6, 9, 12):
        modulus = 2 << d
        target = (1 << d)-1
        for x0, y0 in product(range(1, 32, 4), range(0, 16, 2)):
            for a, b in product(range(0, 33, 4), range(0, 33, 2)):
                if not (a or b):
                    continue
                hits = [i for i in range(9) if (2*(y0+b*i)**2-(x0+a*i)**2) % modulus == target]
                if len(hits) >= 3:
                    assert valuation(2*b*b-a*a) >= d+1-6
                    stats["affine"] += 1
            curved = [(x0+4*i, y0+2*i*i) for i in range(32)]
            hits = [(x, y) for x, y in curved if (2*y*y-x*x) % modulus == target]
            if len(hits) >= 3:
                stats["curved"] += 1
        x = next(i for i in range(1, modulus, 4) if (2*6**2-i*i) % modulus == target)
        z = (x, 6)
        left, right = move(*z, -1), move(*z, 1)
        assert left[1]+right[1] != 2*z[1]
        assert all((2*h*h-t*t) % modulus == target for t, h in (left, z, right))
        assert valuation(right[1]-z[1]) == 1
        stats["non-affine counterexamples"] += 1
    print("Transport", dict(stats))


if __name__ == "__main__":
    totals = Counter()
    for wheel, q, r in product((1, 5, 7), (3, 5, 8), (F(2809, 16384), F(1, 8))):
        totals.update(orbit(wheel, q, r))
    print("Pell", dict(totals))
    diagonal()
    transport()
