"""Cartier sections of one-sided Lambert terms on small ordinary towers."""

from collections import Counter
from functools import cache, reduce
from math import isqrt
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmdual import rank
from quadratic_line_radius_strip_singular_grid_cmdyadic import (
    delta, even, multiply, nearest, ratios, square,
)
from quadratic_line_radius_strip_singular_grid_cmlift import common_series, lambert
from quadratic_line_radius_strip_singular_grid_cmratio import small_masks
from quadratic_line_radius_strip_singular_grid_cmsection import mark


def section(word, stride, degree):
    return sum((word >> (stride*j) & 1) << j for j in range(degree+1))


def tower_branches(bound):
    mask = (1 << (bound+1))-1

    @cache
    def branch(m, b):
        """Return u_m, u_{m-1}, product of s_j and sum of s_j up to m."""
        if m == 2:
            return delta(bound), 0, 1, 0
        modulus = 1 << m
        parent = b % (modulus//2)
        u, previous, factors, total = branch(m-1, parent)
        constant = int(nearest(b, modulus) == nearest(parent, modulus//2))
        assert constant == 1 ^ (b >> (m-1)) ^ (b >> (m-2) & 1)
        root = constant
        rhs = u ^ previous
        while rhs:
            root ^= rhs
            rhs = square(rhs, mask)
        child = multiply(u, square(root, mask), mask)
        return child, u, multiply(root, factors, mask), total ^ root

    return branch


def correction(common, x, factors, bound, steps):
    """The inhomogeneous part of U^steps(common * beta)."""
    value = 0
    for _ in range(steps):
        mask = (1 << (bound+1))-1
        xc = multiply(x & mask, common, mask)
        bound //= 2
        mask = (1 << (bound+1))-1
        value = even(value) ^ multiply(factors & mask, even(xc), mask)
        common = even(common)
    return value


def check_width(s, depth, degree, ordinary, branch, stats):
    q, width = 1 << s, 1 << depth
    stride = 4*q
    modulus = stride*width
    bound = stride*degree
    mask = (1 << (bound+1))-1
    short = (1 << (degree+1))-1
    x = delta(bound)
    progressions = [0]*width
    truths = [0]*width
    radius = isqrt(bound//q)
    for z in range(-radius, radius+1):
        shift = z+2*q*z*z
        if shift >= bound:
            continue
        progressions[z % width] ^= 1 << shift
        label = 8*q*(bound-shift)-1
        if label % 5 in (2, 3):
            truths[z % width] ^= mark(label)
    common = multiply(reduce(xor, progressions), ordinary, mask)
    trace = section(common, stride, degree)
    assert bool(trace) == (s >= 2)
    h = s+depth
    sides, simple = [], []
    for i in range(width):
        b = 1+2*q*(2*i+1)
        lifted = ((1+stride)*b) % (2*modulus)
        assert lifted == b+stride
        beta = lambert(b, modulus, bound)
        u, _, factors, _ = branch(h+2, b)
        assert multiply(x, square(factors, mask), mask) == u == square(beta, mask) ^ beta
        total = branch(h+3, b)[3]
        next_total = branch(h+3, lifted)[3]
        assert total ^ ((h+1) % 2) == beta
        assert next_total ^ ((h+1) % 2) == lambert(lifted, modulus, bound) ^ (i == width-1)
        simple.append(multiply(beta & short, trace, short))
        direct = section(multiply(beta, common, mask), stride, degree)
        assert simple[i] ^ correction(common, x, factors, bound, s+2) == direct
        sides.append(direct)
        stats["sides"] += 1
        stats["missing correction, sides"] += simple[i] != direct
    differences = [a ^ b for a, b in zip(sides, sides[1:]+[sides[0] ^ trace])]
    assert reduce(xor, differences) == trace
    masks = small_masks(width, degree+1)[:width//2]
    tails = [reduce(xor, masks[j:], 0) for j in range(width//2+1)]
    assert tails[0] == 1 and tails[-1] == 0 and all(tails[:-1])
    parents = []
    for address, progression in enumerate(progressions):
        expected = section(multiply(progression, ordinary, mask), stride, degree)
        assert expected >> degree == truths[address]
        a = min(address, width-address)
        reconstructed = no_wrap = no_correction = 0
        for j, theta in enumerate(masks):
            left = (address-1-j) % width
            right = (address+j) % width
            wrap = trace if j >= a else 0
            interval = reduce(xor, (differences[(left+k) % width] for k in range(2*j+1)))
            assert interval == sides[left] ^ sides[right] ^ wrap
            reconstructed ^= multiply(theta, interval, short)
            no_wrap ^= multiply(theta, sides[left] ^ sides[right], short)
            no_correction ^= multiply(theta, simple[left] ^ simple[right] ^ wrap, short)
            stats["intervals"] += 1
        rotated = 0
        for i, difference in enumerate(differences):
            offset = (i-address+1) % width
            rotated ^= multiply(difference, tails[min(offset, width-offset)], short)
        assert expected == rotated == reconstructed
        parents.append(expected)
        stats["parents"] += 1
        stats["odd parents"] += truths[address]
        stats["missing wrap, prefixes"] += no_wrap != expected
        stats["missing wrap, bits"] += (no_wrap ^ expected) >> degree
        stats["missing correction, prefixes"] += no_correction != expected
        stats["missing correction, bits"] += (no_correction ^ expected) >> degree
    assert reduce(xor, parents) == trace
    stats["widths"] += 1
    stats["full difference ranks"] += rank(differences) == width
    stats["full parent ranks"] += rank(parents) == width


def absolute_orbit(s, depth):
    """Form all conjugates independently from direct triangular ratios."""
    q, width = 1 << s, 1 << depth
    degree = 128
    limit = 4*q*degree
    bound = q*limit
    mask = (1 << (bound+1))-1
    short = (1 << (limit+1))-1
    d = delta(bound) ^ delta(bound, 5)
    common = {g: section(multiply(d, f, mask), q, limit)
              for g, f in ratios(s, bound).items()}
    modulus = 4*q*width
    orbit = []
    for g in range(1, 2*modulus, 4):
        b = g*(1+2*q) % (2*modulus)
        lifted = lambert(b, modulus, limit) ^ (b >= modulus)
        value = multiply(lifted, common[g % (4*q)], short)
        orbit.append(section(value, 4*q, degree))
    predicted = q*width+q-(s+1)-int(s % 3 == 0)
    actual = rank(orbit)
    assert actual <= predicted
    print("Absolute s, H, orbit size, rank, predicted", s, depth, len(orbit), actual, predicted)


def rotation_checks():
    degree = 128
    mask = (1 << (degree+1))-1
    for width in (2, 4, 8, 16, 32):
        unit = [1]+[0]*(width-1)
        full = odd = unit
        for n in range(1, degree+1):
            factor = sum(1 << j for j in range(n, degree+1, 2*n))

            def times_factor(word):
                return [v ^ multiply(factor, word[i-1] ^ word[(i+1) % width], mask)
                        for i, v in enumerate(word)]

            full = times_factor(full)
            if n % 2:
                odd = times_factor(odd)
        masks = small_masks(width, degree+1)[:width//2]
        tails = [reduce(xor, masks[j:], 0) for j in range(width//2+1)]
        assert full == [tails[min(i, width-i)] for i in range(width)]
        assert (full != odd) == (width > 2)
        order = 1
        while full != unit:
            squared = [0]*width
            for i, value in enumerate(full):
                squared[(2*i) % width] ^= square(value, mask)
            full = squared
            order *= 2
            assert order <= width//2
        assert order == width//2
        print("Rotation width, order", width, order)


if __name__ == "__main__":
    rotation_checks()
    for window in ((1,), (2, 3), (4, 5)):
        counts = Counter()
        for s in window:
            degree = 64
            bound = (4 << s)*degree
            ordinary = common_series(1 << s, bound)
            branches = tower_branches(bound)
            for depth in range(1, min(s, 4)+1):
                check_width(s, depth, degree, ordinary, branches, counts)
            branches.cache_clear()
        print("Levels", window, dict(counts))
    for s in (2, 3):
        for depth in (1, 2):
            absolute_orbit(s, depth)
