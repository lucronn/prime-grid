"""Endpoint lower bounds for periodic intervals on isolated Gaussian taps."""

from collections import Counter
from math import factorial, gcd, isqrt, lcm
from random import Random

from quadratic_line_radius_rotation import reference
from quadratic_line_radius_strip_difference import address, signed


def grids(taps, side, step, count):
    centers = []
    for h, low in taps:
        if min(h, low, side-1-h, side-1-low) < step:
            continue
        if any(min(abs(h-r), abs(low-c)) <= 2*step for r, c in centers):
            continue
        centers.append((h, low))
        if len(centers) == count:
            return [(r+u*step, c+v*step) for r, c in centers
                    for u in (-1, 0, 1) for v in (-1, 0, 1)]
    raise AssertionError("Insufficient separated taps")


def projection(points, key):
    # A mask records sampled cells in grid order, even when projections interlace.
    pieces = Counter()
    for i, point in enumerate(points):
        pieces[key(point)] |= 1 << i
    return [pieces[k] for k in sorted(pieces)]


def subsets(pieces):
    masks = [0]
    for piece in pieces:
        masks.extend([mask | piece for mask in masks])
    return masks


def intervals(pieces):
    for first in range(len(pieces)):
        mask = 0
        for last in range(first, len(pieces)):
            mask |= pieces[last]
            boundaries = int(first > 0) + int(last+1 < len(pieces))
            yield mask, boundaries


def mixed(mask, corners):
    # Positions 0, 1, 3, 4 of each row-major grid start adjacent 2 by 2 squares.
    return (mask ^ (mask >> 1) ^ (mask >> 3) ^ (mask >> 4)) & corners


def projective_checks(points):
    count = len(points)//9
    corners = sum(0b11011 << (9*i) for i in range(count))
    rows = projection(points, lambda point: point[0])
    cols = projection(points, lambda point: point[1])
    flat = projection(points, lambda point: point)
    assert len(rows) == len(cols) == 3*count and len(flat) == 9*count
    blocks = [511 << (9*i) for i in range(count)]
    images = {0}
    checked = Counter()
    for name, axis, other in (("rows", rows, cols), ("columns", cols, rows),
                              ("flat", flat, blocks)):
        weights = subsets(other)
        for interval, boundaries in intervals(axis):
            for weight in weights:
                image = mixed(interval & weight, corners)
                assert image.bit_count() <= 2*boundaries
                images.add(image)
                checked[name] += 1
    for cell in flat:
        image = mixed(cell, corners)
        assert image.bit_count() <= 4
        images.add(image)
    centers = [1 << (9*i+4) for i in range(count)]
    for target in subsets(centers):
        image = mixed(target, corners)
        needed = target.bit_count()
        assert image.bit_count() == 4*needed
        # Exact minima on the projected images, allowing cancellation of any pair.
        assert (image in images) == (needed <= 1)
        assert any((image ^ other) in images for other in images) == (needed <= 2)
    print("Grids, interval masks, repairs, target subsets", count, dict(checked),
          len(flat), 2**count)


def gaussian_control(a, step, count):
    X = 1 << a
    side = 1 << ((a-3)//2)
    section = reference(X, 16)[::-1]
    assert len(section) == side**2
    rows, cols = Counter(), Counter()
    witnesses = 0
    for t, value in enumerate(section):
        norm = (X-1)**2-X*(1+8*t)
        if any(norm % p == 0 and norm % (p*p) for p in (3, 11)):
            assert not value
            witnesses += 1
        h, low = divmod(t, side)
        rows[h, low % 33] ^= value
        cols[h % 33, low] ^= value
    taps = [divmod(address(y, 1), side) for y in range(1, isqrt(X-2)+1, 2)]
    wrong_row = wrong_col = 0
    for h, low in taps:
        value = section[h*side+low]
        wrong_row += value != rows[h, low % 33]
        wrong_col += value != cols[h % 33, low]
    assert wrong_row and wrong_col
    print("Height, taps, certified zeros, changed rows/columns", a, len(taps),
          witnesses, wrong_row, wrong_col)
    points = grids(taps, side, step, count)
    for h, low in points:
        assert gcd((X-1)**2-X*(1+8*(h*side+low)), step) == 1
    projective_checks(points)


def geometry(a, rng):
    side = 1 << ((a-3)//2)
    wheel, width = 7, 2048
    step = lcm(*range(1, 17), 121)
    bound = isqrt(((1 << a)-2)//wheel**2)
    modulus = bound+1
    prohibited = factorial(width)
    while gcd(modulus, prohibited) != 1:
        modulus += 1
    stride = rng.randrange(modulus)
    starts = [rng.randrange(modulus) for _ in range(2)]
    taps = []
    for start in starts:
        for i in range(width):
            y = signed(start+i*stride, modulus)
            t = address(y, wheel)
            assert gcd(((1 << a)-1)**2-(1 << a)*(1+8*t), step) == 1
            taps.append(divmod(t, side))
    margins, gaps = [], []
    for axis in zip(*taps):
        values = sorted(axis)
        margins.append(min(values[0], side-1-values[-1]))
        gaps.append(min(y-x for x, y in zip(values, values[1:])))
    assert min(margins) >= step and min(gaps) > 2*step
    print("Height, taps, step, margins, gaps", a, len(taps), step, margins, gaps)


if __name__ == "__main__":
    gaussian_control(17, 3, 3)
    gaussian_control(19, 33, 2)
    rng = Random(3311089)
    for height in (113, 173):
        geometry(height, rng)
