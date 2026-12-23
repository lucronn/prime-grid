"""Integrated signed center sums and binary circle checks at small physical heights."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow import chi, forms, multiply, response, solutions
from structure import primes_through


def shell(y):
    points = []
    for eps, delta in product((0, 1), repeat=2):
        poly = [(0, ())]
        for origin, weight in zip((1, 2*eps, 1, 2*delta), (1, 1, 3, 3), strict=True):
            poly = multiply(poly, origin, weight, 2*y)
        row = [point for degree, point in poly if degree == 2*y]
        if row:
            points.append(row)
    return points


def direct(points, n, x0, spacing):
    q = 1 << n
    shifts = np.array([x0*(spacing*i-q//8) % q for i in range(-2, 2)])
    plus = np.zeros(4, dtype=np.int64)
    minus = np.zeros_like(plus)
    wrong = np.zeros_like(plus)
    for group in points:
        x = forms(group[0])[0]//2
        base = solutions(group[0], n, 0, 0, (x0-x)//4)
        # Choose an exact integer representative only for the center outputs modulo 4Q.
        # The high-coset sum evaluates all Q^2 centers for the chart.
        for start in range(0, len(group), 16):
            hist = response(base, n, np.array(group[start:start+16]), True)
            plus += hist[:, shifts].sum(axis=0)
            minus += hist[:, (shifts+q//2) % q].sum(axis=0)
            naive = (shifts+x0*(q//8)) % q
            wrong += (hist[:, naive]-hist[:, (naive+q//2) % q]).sum(axis=0)
    return plus, minus, wrong


def replay(wheel, k, stop):
    size = wheel << k
    n = (size-1).bit_length()+2
    q = 1 << n
    spacing = size//4
    assert spacing % (1 << ((n+1)//2)) == 0
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        coefficients_y = coefficients(factor(y//2-1), y)[0]
        points = shell(y)
        actual = Counter((forms(z)[0]//2-1)//4 for group in points for z in group)
        assert actual == coefficients_y
        for x0 in range(1, size, 4):
            norm = 2*y*y-x0*x0
            if (norm+1) % 16 != 8 or gcd(norm, wheel) != 1:
                continue
            want = np.array([coefficients_y[(x0-1)//4+i*spacing] for i in range(-2, 2)])
            if stop and not want.any():
                continue
            plus, minus, wrong = direct(points, n, x0, spacing)
            signed = chi(x0)*(plus-minus)
            assert np.array_equal(signed, 8*q*want)
            stats["roots"] += 1
            stats["contributions"] += int(want.sum())
            stats["negative"] += int(want[:2].sum())
            stats["no negative bin"] += int(np.count_nonzero(chi(x0)*plus != 8*q*want))
            stats["no half shift"] += int(np.count_nonzero(chi(x0)*wrong != 8*q*want))
            for width in (1, 2, 4):
                for offset in range(width):
                    numerator = int(signed[offset::width].sum())
                    count = int(want[offset::width].sum())
                    assert numerator//(8*q) == count
                    assert numerator*pow(8*q, -1, 31) % 31 == count
                    stats["nodes"] += 1
            if stop:
                print("Occupied start", wheel, y, x0, want.tolist())
                return stats
    assert not stop
    return stats


def valuation(t):
    return (t & -t).bit_length()-1


def circles(limit):
    primes = set(primes_through(limit))
    disks = defaultdict(list)
    for a in range(-isqrt(limit)//4-1, isqrt(limit)//4+1):
        for b in range(-isqrt(limit)//2, isqrt(limit)//2+1):
            x, y = 4*a+1, 2*b
            if x*x+y*y <= limit:
                disks[x*x+y*y].append((x, y))
    stats = Counter()
    for radius, points in disks.items():
        n, expected = radius, 0
        for prime in primes:
            if prime % 4 != 1 or n % prime:
                continue
            count = 0
            while n % prime == 0:
                count += 1
                n //= prime
            b = disks[prime][0][1]
            expected += ((1 << valuation(count+1))-1) << (valuation(b)-1)
        address = [(y*y+2*x*y-x*x+1)//8 for x, y in points]
        for g, h in ((1, 1), (3, -5), (-17, 9)):
            linear = [g*((x-1)//4)+h*(y//4) for x, y in points]
            for values in (address, linear):
                first = next(i for i in range(256) if sum(v & i == i for v in values) % 2)
                assert first == expected
                stats["orders"] += 1
            for a in range(expected+1):
                for b in range(expected+1-a):
                    bit = sum((v & a == a) and (w & b == b)
                              for v, w in zip(linear, address, strict=True)) % 2
                    assert bit == (a+b == expected and a & b == 0)
                    stats["homogeneous bits"] += 1
        stats["radii"] += 1
    print("Circle controls", dict(stats))


if __name__ == "__main__":
    print("Pure physical", dict(replay(1, 6, False)))
    print("Wheel physical", dict(replay(5, 9, True)))
    circles(4096)
