"""Collapse both signs of every Laurent offset before evaluating the target bit."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmdyadic import (
    delta, multiply, nearest, offset, positions, square,
)
from quadratic_line_radius_strip_singular_grid_cmdual import rank
from quadratic_line_radius_strip_singular_grid_cmratio import small_masks
from quadratic_line_radius_strip_singular_grid_cmsection import mark, product


def valuation(word):
    assert word
    return (word & -word).bit_length()-1


def lambert(w, modulus, bound):
    value = 0
    for offset in (w % modulus, -w % modulus):
        for d in range(offset, bound+1, modulus):
            for j in range(d, bound+1, d):
                value ^= 1 << j
    return value


def tower_tests():
    bound = 1024
    mask = (1 << (bound+1))-1
    current = {1: (delta(bound), 0, 0)}
    checks = 0
    for h in range(7):
        modulus = 4 << h
        following = {}
        for w, (u, previous, partial) in current.items():
            rhs = u ^ previous
            root = 0
            while rhs:
                root ^= rhs
                rhs = square(rhs, mask)
            partial ^= root
            assert lambert(w, modulus, bound) == partial
            checks += 1
            for nxt in (w, w+modulus):
                at_zero = nearest(nxt, 2*modulus) == nearest(w, modulus)
                new_u = multiply(u, square(root ^ at_zero, mask), mask)
                following[nxt] = new_u, u, partial
        current = following
    print("Tate and Lambert checks", checks)


def common_series(q, target):
    bound = q*target
    numerator = delta(bound) ^ delta(bound, 5)
    ordinary = product(numerator, 2*bound, bound)
    # Read the q-section without repeatedly shifting the full series.
    packed = ordinary.to_bytes((bound+8)//8, "little")
    return sum(((packed[i//8] >> (i%8)) & 1) << (i//q)
               for i in range(0, bound+1, q))


def orders(q, width, address):
    a = min(address, width-address)
    sign = 1 if 2*address < width else -1
    for j in range(width//2):
        if j < a-1:
            yield 2*q*(j*(j+1)+2*a-1)+sign
        elif j == a-1:
            yield 2*q*a*a+sign*a
        else:
            yield 2*q*j*(j+1)


def check_width(q, width, target, ordinary, stats):
    mask = (1 << (target+1))-1
    progressions = [0]*width
    truths = [0]*width
    # Uncomposed integer counts include all traces and square contents.
    for z in range(-isqrt(target//q), isqrt(target//q)+1):
        shift = z+2*q*z*z
        if shift >= target:
            continue
        progressions[z % width] ^= 1 << shift
        number = 8*q*(target-shift)-1
        if number % 5 in (2, 3):
            truths[z % width] ^= mark(number)
    unrestricted = 0
    for word in progressions:
        unrestricted ^= word
    common = multiply(unrestricted, ordinary, mask)
    leading = valuation(common)
    scale = 4*q
    small = small_masks(width, target//scale+1)
    beta = [lambert(1+2*q*(2*i+1), 4*q*width, target) for i in range(width)]
    terms = []
    for j in range(width//2):
        theta = sum(1 << (scale*i) for i in positions(small[j]))
        terms.append(multiply(theta, common, mask))

    for address, progression in enumerate(progressions):
        a = min(address, width-address)
        expected = multiply(progression, ordinary, mask)
        paired = []
        pivot = initial = 0
        central = left = 0
        for j, order in enumerate(orders(q, width, address)):
            first = beta[(address+j) % width]
            second = beta[(address-1-j) % width]
            column = multiply(first ^ second ^ int(j >= a), terms[j], mask)
            paired.append(column)
            if j >= a:
                central ^= terms[j]
            left ^= multiply(first, terms[j], mask)
            pivot = pivot ^ column if j < a else column
            if j == max(a-1, 0):
                initial = pivot
            assert valuation(pivot) == order+leading
            stats["pivots"] += 1
        assert rank(paired) == width//2
        answer = 0
        for column in paired:
            answer ^= column
            stats["contributing terms"] += column >> target
        assert answer == expected and answer >> target == truths[address]
        stats["prefixes"] += 1
        stats["odd parents"] += truths[address]
        stats["nonzero origins"] += address != 0
        stats["odd shifted parents"] += bool(address) and truths[address]
        stats["central misses"] += (central ^ answer) >> target
        stats["missing reflected side"] += (central ^ left ^ answer) >> target
        stats["leading block misses"] += (initial ^ answer) >> target
        stats["prefix bits"] += target+1


def orbit_checks():
    bound = (1 << 15)-1
    series = product(delta(bound) ^ delta(bound, 5), 2*bound, bound)
    stats = Counter()
    for h in range(1, 6):
        width = 1 << h
        masks = dict.fromkeys(range(1, 4*width, 4), 0)
        radius = isqrt(8*bound+1)
        for x in range(-radius, radius+1):
            if x % 4 == 1:
                masks[x % (4*width)] ^= series << ((x*x-1)//8)
        packed = [(masks[pow(5, i, 4*width)] & ((1 << (bound+1))-1)).to_bytes(
            (bound+1)//8, "little") for i in range(width)]
        for s in range(1, 6):
            mu = (s+1)//2+int(s % 6 == 2)
            samples = [sum(((word[j//8] >> (j%8)) & 1) << (j >> s)
                           for j in range(0, 1024 << s, 1 << s)) for word in packed]
            assert rank(samples) == max(0, width-mu)
            stats["functional ranks"] += 1
        for k in range(1, 8):
            j = 1 << (2*k)
            row = sum(((word[j//8] >> (j%8)) & 1) << i for i, word in enumerate(packed))
            cyclic = (1 << width)-1
            rotations = [((row << i) | (row >> (width-i))) & cyclic for i in range(width)]
            assert rank(rotations) == max(0, width-k-offset(k))
            stats["scalar ranks"] += 1
    print("Orbit checks", dict(stats))


if __name__ == "__main__":
    tower_tests()
    orbit_checks()
    for window in ((1, 2, 3), (4, 5)):
        totals = Counter()
        for s in window:
            q = 1 << s
            for r in (2, 3, 4):
                target = q*4**r
                ordinary = common_series(q, target)
                for h in range(1, r+1):
                    check_width(q, 1 << h, target, ordinary, totals)
        print("Levels", window, dict(totals))
