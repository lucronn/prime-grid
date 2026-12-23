"""Combine clipped affine sections before a common square correction."""

from collections import Counter
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmspinoddeisternary import triangular_product
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from theta_decode import Field, powers


def grids(size, q, d, wheel):
    stride, step = size//q, 3*size//8
    for y in range(size//4, size//4+step, 2):
        if not y % 3:
            continue
        for x in range(1, stride, 4):
            n = 2*y*y-x*x
            if (n+1) % (2 << d) == 1 << d and gcd(n, wheel) == 1:
                yield x, y


def physical(batch, size, q, tags, stats):
    """Scan in physical order, labeling the selected norms by divisor count."""
    rank = result = 0
    for x0, y0 in batch:
        for y in (y0, y0+3*size//8):
            for i in range(-q, q):
                x = x0+i*(size//q)
                n = 2*y*y-x*x
                if not (abs(x) < y and size*size//8 <= n < size*size):
                    continue
                stats["positions"] += 1
                stats["negative"] += x < 0
                if not x % 3:
                    stats["holes"] += 1
                else:
                    divisors = 1
                    for _, e in factors(n):
                        divisors *= e+1
                    if divisors//2 % 2:
                        result ^= tags[rank]
                rank += 1
    return rank, result


def combine(batch, size, q, tags, product, stats):
    stride = size//q
    unit = stride//4
    assert 2*unit % q == 0
    array = [[0]*(q*q) for _ in range(q)]
    rank = no_center = no_translation = no_gap = 0
    for x0, y0 in batch:
        for y in (y0, y0+3*size//8):
            lower = max(size*size//8, y*y+1)
            previous_end = None
            for base in (x0-size, x0):
                indices = [j for j in range(q)
                           if lower <= 2*y*y-(base+stride*j)**2 < size*size]
                if not indices:
                    stats["empty"] += 1
                    continue
                first, last = indices[0], indices[-1]
                assert indices == list(range(first, last+1))
                weight = tags[(rank-first) % len(tags)]
                gap = 0
                if previous_end is not None:
                    gap = first+q-previous_end-1
                    stats["gaps"] += gap > 0
                previous_end = last
                origin = (2*y*y-base*base-7)//8
                for j in range(q):
                    linear = origin - unit*base*j
                    for h in range(q*q):
                        m = linear-2*unit*unit*h
                        if lower <= 8*m+7 < size*size and product[m]:
                            array[j][h] ^= weight
                    m = linear-2*unit*unit*j*j
                    tag = tags[(rank-first+j) % len(tags)]
                    if size*size//8 <= 8*m+7 < size*size and product[m]:
                        no_center ^= tag
                    if lower <= 8*m+7 < size*size and product[m]:
                        no_gap ^= tags[(rank-first+j+gap) % len(tags)]
                    shifted = (2*y*y-(x0+stride*j)**2-7)//8
                    if lower <= 8*shifted+7 < size*size and product[shifted]:
                        no_translation ^= tag
                rank += len(indices)
    return rank, array, (no_center, no_translation, no_gap)


def contract(array, field, tags):
    """Perform controlled affine shifts and the geometric product."""
    q = len(array)
    direct = mixed_missing = 0
    for j, row in enumerate(array):
        direct ^= field.mul(tags[j], row[j*j])
        unmixed = sum(1 << (2*b) for b in range(q.bit_length()-1) if j >> b & 1)
        mixed_missing ^= field.mul(tags[j], row[unmixed])
    for b in range(q.bit_length()-1):
        for j, row in enumerate(array):
            if j >> b & 1:
                shift = j << b
                array[j] = row[shift:]+row[:shift]
    poly = [row[0] for row in array]
    for b in range(q.bit_length()-1):
        step = 1 << b
        poly = [field.mul(entry, tags[step]) ^ (poly[j-step] if j >= step else 0)
                for j, entry in enumerate(poly)]
    assert poly[-1] == direct
    return direct, mixed_missing


def check(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    inputs = list(grids(size, q, d, wheel))
    products = [triangular_product(size*size//8, a, b) for a, b in ((1, 6), (4, 3))]
    field = Field(8)
    tags = powers(field, field.generator(85), 85)
    stats = Counter()
    for i in range(0, len(inputs), 2):
        batch = [inputs[i], inputs[(i+1) % len(inputs)]]
        ranks, expected = physical(batch, size, q, tags, stats)
        assert ranks <= len(tags)
        for product in products:
            stats["words"] += 1
            total, array, wrong = combine(batch, size, q, tags, product, stats)
            answer, mixed = contract(array, field, tags)
            assert total == ranks and answer == expected
            for name, value in zip(("center", "translation", "gap", "mixed"), (*wrong, mixed)):
                stats[name] += value != expected
    print("Shape, grids", (wheel, k, d, s), len(inputs), dict(stats))
    return stats


if __name__ == "__main__":
    total = Counter()
    for parameters in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        total.update(check(*parameters))
    assert all(total[name] for name in ("center", "translation", "gap", "mixed"))
