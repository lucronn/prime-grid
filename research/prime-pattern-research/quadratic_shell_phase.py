"""Complete dyadic Fourier coefficients of the one-layer relative norm mask."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd
from time import process_time

import numpy as np

from quadratic_collision import conjugate, multiply
from quadratic_gaussian import bilinear, rotation
from quadratic_lift import seeds
from quadratic_reverse import norm
from root_scale_lattice import exact


def signed_add(hist, exponent, weight, period):
    """Canonical integer coefficients in the power basis of a binary root of unity."""
    position = exponent % period
    if position >= period//2:
        hist[position-period//2] -= weight
    else:
        hist[position] += weight


def orbit(point):
    for first in (point, conjugate(point)):
        current = first
        for _ in range(8):
            yield current
            current = rotation(current)


@cache
def orientations(h):
    points = np.array([v for r in seeds(h) for v in orbit(r)], dtype=np.int64).T
    assert points.shape == (4, h*h)
    assert np.all((norm(points)+1) % (2*h) == 0) and np.all(bilinear(points) % h == 0)
    return points


def direct(w, h, period):
    """Average over the original full dyadic mask in units of 1/period²."""
    if period == 1:
        return {0: 1}
    size = max(8, min(period, h))
    points = orientations(size)
    if period <= size:
        phases = np.array(w) @ points
    else:
        m = period//size
        # A lift r+h*t has r.t = -(Q(r)+1)/(2h) modulo h/2.
        # All characters varying on this affine hyperplane sum to zero.
        indices = np.argmax(points % 2, axis=0)
        pivot = points[indices, np.arange(size*size)] % m
        inverse = np.array([pow(j, -1, m) if j%2 else 0 for j in range(m)])
        f = np.array(w)[indices]*inverse[pivot] % m
        keep = np.all((points*f-np.array(w)[:, None]) % m == 0, axis=0)
        selected = points[:, keep]
        phases = np.array(w) @ selected-size*f[keep]*((norm(selected)+1)//(2*size))
    hist = np.bincount(phases % period, minlength=period)
    diff = hist[:period//2]-hist[period//2:]
    return {int(i): exact(int(diff[i])*period**2, size**2) for i in np.flatnonzero(diff)}


def local_representative(u, v, period):
    """Construct any lift of the prescribed relative norm through the needed bits."""
    point = (1, 0, 0, 0)
    while u % 2 == 0:
        u, v = u+v, u//2+v
        point = multiply(point, (1, -1, 0, 0))
    root = next(r for r in product(range(8), repeat=4)
                if (norm(r)-u) % 16 == 0 and (bilinear(r)-v) % 8 == 0)
    size = 8
    while size < period:
        for bits in product((0, 1), repeat=4):
            trial = tuple(a+size*b for a, b in zip(root, bits))
            if (norm(trial)-u) % (4*size) == 0 and (bilinear(trial)-v) % (2*size) == 0:
                root = trial
                break
        else:
            raise AssertionError("unit lift failed")
        size *= 2
    return multiply(point, root)


def odd_root(a, b, c, start, modulus):
    """Solve a*x²+b*x+c=0 with an odd derivative by precision doubling."""
    x, precision = start, 2
    while precision < modulus:
        precision = min(precision**2, modulus)
        x = (x-(a*x*x+b*x+c)*pow(2*a*x+b, -1, precision)) % precision
    assert (a*x*x+b*x+c) % modulus == 0
    return x


def real_root(u, v, period):
    """Square root of -(u+v√2) in the local real field, for primitive w."""
    if u % 2:
        ramified = False
    elif v % 2 == 0 and u % 4 == 2:
        u, v = u//2, v//2
        ramified = True
    else:
        return None
    if v % 2:
        return None
    d = -v//2
    if (-u-1-2*d*d) % 8:
        return None
    square = odd_root(1, u, 2*d*d, 1, 8*period)
    a = 1+4*odd_root(2, 1, -exact(square-1, 8), 0, period)
    b = d*pow(a, -1, period) % period
    return (2*b, a) if ramified else (a, b)


def gauss(bits, unit, period):
    """Return exponents of positive roots and the binary log of their denominator."""
    assert bits >= 2 and unit % 2
    if bits % 2:
        return [unit*(period//8)], (bits-1)//2
    return [0, unit*(period//4)], bits//2


def scalar_phase(u, v, h, period, twist=1):
    """Exact full phase for a represented pair, scaled by period². Odd CRT twist."""
    assert h >= 8 and h & (h-1) == 0
    assert period > 0 and period & (period-1) == 0 and period <= h*h//2 and twist % 2
    if u == 0:
        assert v == 0
        return {0: period**2}
    if period == 1:
        return {0: 1}
    common = gcd(u, v)
    bits_removed = min(((common & -common).bit_length()-1)//2, period.bit_length()-1)
    if bits_removed:
        scale = 2**bits_removed
        lower = scalar_phase(u//scale**2, v//scale**2, h, period//scale, twist)
        return {scale*j: scale**2*c for j, c in lower.items()}
    if period < 256:
        w = local_representative(u, v, period)
        return direct(tuple(twist*a % period for a in w), h, period)
    root = real_root(u, v, period)
    if root is None:
        return {}
    a, b = (twist*x % period for x in root)
    if period > h and (b+(h//4)*a) % (period//h):
        return {}
    bits = period.bit_length()-1
    level = bits-5
    if a % 2:
        second = (a*a-2*b*b)*pow(a, -1, period)
        left, first_power = gauss(level, -a, period)
        right, second_power = gauss(level-1, -second, period)
    elif a % 4 == 2:
        half = a//2
        second = (2*half*half-b*b)*pow(half, -1, period)
        left, first_power = gauss(level-1, -half, period)
        right, second_power = gauss(level-1, -second, period)
    else:
        left, right = [0], [0]
        first_power, second_power = level-2, 0
    weight = 2**(2*bits-6-first_power-second_power)
    hist = Counter()
    for x, y in product(left, right):
        signed_add(hist, a+x+y, weight, period)
        signed_add(hist, -a-x-y, weight, period)
    return {j: c for j, c in hist.items() if c}


def full_circle():
    """Direct comparison at P=h=1024, in batches of canonical seeds."""
    h = 1024
    targets = [(1, 3, -2, -1), (1, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0),
               (1, 0, -1, 0), (1, 1, 1, 3), (2, 1, 2, -1)]
    # Derive two ramified roots from the known norm 15 unit.
    targets.extend(multiply((1, 3, -2, -1), z) for z in ((0, 1, 0, -1), (2, 1, 0, -1)))
    expected = [Counter() for _ in targets]
    visits = 0
    for base in seeds(8):
        points = np.array(base, dtype=np.int64).reshape(4, 1)
        size = 8
        while size < h:
            first = (norm(points)+1)//(2*size) % 2
            second = bilinear(points)//size % 2
            children = []
            for i, j in product((0, 1), repeat=2):
                bits = np.array([first ^ second, j ^ second, first*0+i, first*0+j])
                children.append(points+size*bits)
            points = np.concatenate(children, axis=1)
            size *= 2
        assert np.all((norm(points)+1) % (2*h) == 0) and np.all(bilinear(points) % h == 0)
        visits += 16*points.shape[1]
        for w, hist in zip(targets, expected):
            for rotated in orbit(w):
                values = np.bincount(np.array(rotated) @ points % h, minlength=h)
                for j in np.flatnonzero(values):
                    signed_add(hist, int(j), int(values[j]), h)
    assert visits == h*h
    live = 0
    for w, hist in zip(targets, expected):
        result = scalar_phase(norm(w), bilinear(w), h, h)
        assert result == {j: c for j, c in hist.items() if c}
        live += bool(result)
    print("Complete circle, signed comparisons, nonzero", visits, len(targets), live)


def comparison():
    counts = Counter()
    for h in (8, 16, 32, 64, 128):
        table = list(seeds(h))
        examples = [(0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0),
                    (1, 3, -2, -1), (3, 1, 2, 3), (2, 6, -4, -2)]
        examples.extend((j, 3, j-2, j**2-5) for j in range(1, 10))
        examples.extend(table[i] for i in (0, len(table)//2, -1))
        for bits in range(2*h.bit_length()-2):
            period = 2**bits
            for w, twist in product(examples, (1, -pow(15, -1, period) if period > 1 else 1)):
                expected = direct(tuple(a*twist % period for a in w), h, period)
                result = scalar_phase(norm(w), bilinear(w), h, period, twist)
                assert expected == result, (h, period, w, twist, expected, result)
                branch = "closed" if period >= 256 and gcd(2, *w) == 1 else "small or reduced"
                counts[branch] += 1
                counts[branch+" live"] += bool(result)
    print("Exact comparisons", dict(counts))


if __name__ == "__main__":
    start = process_time()
    comparison()
    full_circle()
    print("CPU excluding imports", process_time()-start)
