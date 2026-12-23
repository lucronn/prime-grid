"""Shared dyadic root for all ranks and vertical lifts in a low class."""

from collections import Counter
from math import gcd, isqrt
from random import Random
from time import process_time_ns


STATS = Counter()


def minimum(length, modulus, slope, start):
    """Euclidean minimum of a modular progression, as in prime_norm_extrema."""
    best = modulus
    while length:
        slope %= modulus
        start %= modulus
        if 2*slope > modulus:
            start = (start+(length-1)*slope) % modulus
            slope = modulus-slope
        best = min(best, start)
        if not slope or not best:
            break
        length = (start+(length-1)*slope)//modulus
        modulus, slope, start = slope, -modulus, start-modulus
    return best


def extrema(n, size, start, slope, modulus):
    """Invert the image lattice, including when the step is zero."""
    common = gcd(slope, modulus)
    base = (start+size) % common-size
    if base >= size:
        return []
    period = modulus//common
    length = 1+(size-1-base)//common
    inverse = pow(slope//common, -1, period)
    initial = inverse*((base-start)//common)
    low = minimum(length, period, inverse, initial)
    if low >= n:
        return []
    high = n-1-minimum(length, period, -inverse, n-1-initial)
    return [(i, (start+i*slope+size) % modulus-size) for i in sorted({low, high})]


def low_root(target, bits):
    root, precision = target % 2, 1
    while precision < bits:
        precision = min(bits, 2*precision)
        modulus = 1 << precision
        correction = (target-root*(2*root+1))*pow(4*root+1, -1, modulus)
        root = (root+correction) % modulus
    assert (root*(2*root+1)-target) % (1 << bits) == 0
    return root


def sublevel(a, b, c, high, bound):
    """Return the integer interval where a*t²+b*t+c <= bound."""
    if not a:
        assert b < 0
        return max(0, -((bound-c)//(-b))), high
    discriminant = b*b-4*a*(c-bound)
    assert discriminant.bit_length() <= 650
    if discriminant < 0:
        return 1, 0
    radius = isqrt(discriminant)
    return max(0, -((radius+b)//(2*a))), min(high, (radius-b)//(2*a))


def short_band(first, step, scale, y, ends, unit, verify):
    left, lo = ends[0]
    right, hi = ends[-1]
    span = right-left
    divisor = max(1, span)
    x0 = (12*lo+3*unit//scale)*divisor
    dx = 12*(hi-lo)
    y0 = y*unit//scale
    intercept = first*unit//scale**2
    slope = step*unit//scale**2
    a = dx*dx
    b = 2*x0*dx-slope*unit*divisor**2
    c = x0*x0+(2*y0*y0-(intercept+left*slope)*unit)*divisor**2
    tolerance = (unit << 20)*divisor**2
    low, high = sublevel(a, b, c, span, tolerance)
    cut, end = sublevel(a, b, c, span, -tolerance-1)
    if cut > end:
        runs = [(low, high)]
    else:
        runs = [(low, cut-1), (end+1, high)]
    assert sum(max(0, j-i+1) for i, j in runs) <= 2
    result = [left+i for start, stop in runs for i in range(start, stop+1)]
    if verify:
        assert result == [left+i for i in range(span+1) if abs((a*i+b)*i+c) <= tolerance]
    return result


def line(r, s, width_bits, n, first, step, y0):
    scale = 1 << r
    size = 1 << s
    width = scale << width_bits
    modulus = 4*size*width
    bits = modulus.bit_length()-1
    block = 1 << ((bits+1)//2)
    level = (first-17)//72
    stride = step//72
    assert 0 < n <= size and scale**2 < first < step < 5*scale**2
    assert 8*step > 9*scale**2 and first % 72 == 17 and step % 72 == 0
    assert first % 5 == 1 and step % 5 == 0
    assert 2*stride**2 % modulus == 0 and stride*block % modulus == 0
    root = low_root(level-(y0*y0-4)//36, bits)
    inverse = pow(4*root+1, -1, modulus)
    vertical = -block*y0*inverse % modulus
    rank = stride*inverse % modulus
    return scale, size, width, modulus, block, root, vertical, rank


def codes(data, count, precision):
    _, _, width, modulus, _, root, vertical, _ = data
    mask = (1 << precision)-1
    value = ((root+width//2) % modulus << precision)//modulus
    weights = [((vertical << j) % modulus << precision)//modulus
               for j in range(count.bit_length())]
    for v in range(count):
        if v:
            for j in range((v & -v).bit_length()-1):
                value -= weights[j]
                STATS["counter updates"] += 1
            value = (value+weights[(v & -v).bit_length()-1]) & mask
            STATS["counter updates"] += 1
        yield value


def recover(data, n, first, step, y0, v, precision=128, code=None, verify=True):
    scale, size, width, modulus, block, root, vertical, rank = data
    y = y0+18*block*v
    unit = 1 << max(64, precision-64)
    power = 1 << precision
    if code is None:
        code = (root+width//2) % modulus * power//modulus
        code += sum((vertical << j) % modulus * power//modulus
                    for j in range(v.bit_length()) if (v >> j) & 1)
        code %= power
    if verify:
        exact = (root+width//2+vertical*v) % modulus
        assert (exact*power-code*modulus) % (power*modulus) < (1+v.bit_count())*modulus
    small = 4*size**2
    digit = power//small
    start, low = divmod(code, digit)
    slope, rem = divmod(rank*power//modulus, digit)
    ends = extrema(n, size, start, slope, small)
    if verify:
        direct = [(i, (start+slope*i+size) % small-size) for i in range(n)]
        direct = [pair for pair in direct if pair[1] < size]
        assert ends == sorted(set(direct[:1]+direct[-1:]))
        if precision == 128:
            STATS["strip ends", len(ends)] += 1
            STATS["coarse visits"] += len(direct)
    if not ends:
        return set()
    lifts = []
    for i, w in ends:
        scaled = (w*digit+low+i*rem)*(modulus//scale)-power*(width//(2*scale))
        lifts.append((i, scaled*unit//power))
    proposals = short_band(first, step, scale, y, lifts, unit, verify)
    found = set()
    for i in proposals:
        if (start+i*slope+size) % small >= 2*size:
            continue
        horizontal = (root+width//2+vertical*v+i*rank) % modulus-width//2
        x = abs(12*horizontal+3)
        if precision == 192:
            STATS["wide corrections"] += 1
        if precision == 128:
            STATS["full corrections"] += 1
        if -width//2 <= horizontal < width//2 and x*x+2*y*y == first+i*step:
            found.add((i, x, y))
        elif precision == 128:
            STATS["false proposals"] += 1
        elif precision == 192:
            STATS["wide false proposals"] += 1
    return found


def controls(data, count, index, x, v):
    _, size, width, modulus, _, root, vertical, rank = data
    horizontal = (x-3)//12 if x % 12 == 3 else (-x-3)//12
    for shrink, keep in ((1, False), (4, True), (16, True)):
        period = 4*size**2//shrink
        digit = width//size
        start, a = divmod((root+width//2+vertical*v) % (modulus//shrink), digit)
        step, b = divmod(rank % (modulus//shrink), digit)
        ends = extrema(count, size, start, step, period)
        points = [(i, digit*w+(a+i*b if keep else 0)-width//2) for i, w in ends]
        left, lo = points[0]
        right, hi = points[-1]
        exact = (lo == horizontal if left == right else
                 (right-left)*horizontal == (right-index)*lo+(index-left)*hi)
        STATS["missed interpolation", shrink, keep] += not exact


def miniature(r, s, n):
    scale = 1 << r
    bits = r+s+4
    unit = 360 << (bits//2)
    step = unit*((5*scale**2//(2*unit)) | 1)
    first = 17+72*(scale**2//72+1)
    while first % 5 != 1:
        first += 72
    ymax = isqrt((first+(n-1)*step)//2)
    assert isqrt(first+(n-1)*step)+3 < 24*scale
    block = 1 << ((bits+1)//2)
    actual = set()
    for offset in (2, 16):
        for y0 in range(offset, min(ymax+1, offset+18*block), 18):
            data = line(r, s, 2, n, first, step, y0)
            count = 1+(ymax-y0)//(18*block)
            for v, code in enumerate(codes(data, count, 128)):
                STATS["miniature verticals"] += 1
                actual.update(recover(data, n, first, step, y0, v, code=code))
    reference = set()
    for i in range(n):
        label = first+i*step
        for x in range(3, isqrt(label)+1, 6):
            y = isqrt((label-x*x)//2)
            if y and x*x+2*y*y == label:
                reference.add((i, x, y))
    assert actual == reference
    STATS["miniature triples"] += len(actual)
    for i, x, y in actual:
        v = y//(18*block)
        data = line(r, s, 2, n, first, step, y-18*block*v)
        controls(data, n, i, x, v)
        STATS["x sign", x % 12] += 1
        STATS["y class", y % 18] += 1
        STATS["endpoint", min(1, i), i == n-1] += 1
    print("miniature", r, n, len(actual))


def planted():
    random = Random(20261220)
    for r, precision in ((96, 128), (160, 128), (160, 192), (224, 192)):
        scale = 1 << r
        bits = r+16
        block = 1 << ((bits+1)//2)
        unit = 360 << (bits//2)
        step = unit*((5*scale**2//(2*unit)) | 1)
        for _ in range(12):
            x = 12*(5*random.randrange(scale//52, scale//48))+3
            y = 90*random.randrange(scale//450)+16
            v, rem = divmod((y-16)//18, block)
            y0 = 18*rem+16
            first = x*x+2*y*y
            data = line(r, 5, 9, 31, first, step, y0)
            assert (0, x, y) in recover(data, 31, first, step, y0, v, precision)
            if precision == 128:
                STATS["short accumulator misses"] += (0, x, y) not in recover(
                    data, 31, first, step, y0, v, precision=16)
            shifted = first+360*(1 << bits)
            key = "false proposals" if precision == 128 else "wide false proposals"
            before = STATS[key]
            assert (0, x, y) not in recover(data, 31, shifted, step, y0, v, precision)
            assert STATS[key] > before

    scale = 1 << 97
    n0 = 5*(scale//50)
    x0, x1 = 12*n0+3, 12*(n0+scale//16)+3
    first, step = x0*x0+512, x1*x1-x0*x0
    data = line(97, 5, 9, 31, first, step, 16)
    assert recover(data, 31, first, step, 16, 0) == {(0, x0, 16), (1, x1, 16)}


def strip_controls():
    size = 8
    for factor in (1, 2, 4):
        modulus = factor*size**2
        failed = 0
        for start in range(modulus):
            for slope in range(modulus):
                expected = [(i, (start+slope*i+size) % modulus-size) for i in range(size)]
                expected = [p for p in expected if p[1] < size]
                ends = extrema(size, size, start, slope, modulus)
                assert ends == sorted(set(expected[:1]+expected[-1:]))
                if len(expected) >= 3:
                    (a, b), (c, d) = ends
                    failed += any((y-b)*(c-a) != (x-a)*(d-b) for x, y in expected)
        print("short strip", modulus, "noncollinear", failed)
        assert bool(failed) == (factor == 1)


def timing(r):
    scale = 1 << r
    unit = 360 << ((r+20)//2)
    block = 1 << ((r+20)//2)
    step = unit*((5*scale**2//(2*unit)) | 1)
    x0, y0 = 12*(5*(scale//50))+3, 16
    first = x0*x0+2*(y0+18*block*20)**2

    def quick():
        data = line(r, 9, 9, 509, first, step, y0)
        found = set()
        for v, code in enumerate(codes(data, 48, 128)):
            found.update(recover(data, 509, first, step, y0, v, code=code, verify=False))
        return found

    def sweep():
        found = set()
        for v in range(48):
            y = y0+18*block*v
            square = first-2*y*y
            for i in range(509):
                x = isqrt(square)
                if x*x == square:
                    found.add((i, x, y))
                square += step
        return found

    before = STATS["full corrections"]
    answers = []
    for method in (quick, sweep, sweep, quick):
        start = process_time_ns()
        answers.append(method())
        print("kernel", r, method.__name__, process_time_ns()-start, "ns")
    assert (0, x0, y0+18*block*20) in answers[0] and all(a == answers[0] for a in answers)
    print("per order", len(answers[0]), "hits", (STATS["full corrections"]-before)//2,
          "full corrections")


if __name__ == "__main__":
    for grid in ((9, 3, 7), (10, 3, 7), (12, 4, 13), (13, 5, 31)):
        miniature(*grid)
    planted()
    for key in (("strip ends", 0), ("strip ends", 2), ("x sign", 3), ("x sign", 9),
                ("y class", 2), ("y class", 16), "short accumulator misses"):
        assert STATS[key] > 0, key
    print(STATS)
    strip_controls()
    timing(126)
    timing(194)
