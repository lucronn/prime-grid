"""Cancel the square term and compare grouped Lambert and mod-five numerators."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmsection import product, series_inputs


def shifted(series, offsets, bound):
    value = 0
    for i in offsets:
        value ^= series << i
    return value & ((1 << (bound+1))-1)


def grouped(bound):
    series = 0
    visits = 0
    for k in range(1, isqrt(bound//2)+1):
        for exponent in range(k*(2*k+1), bound+1, 2*k):
            series ^= 1 << exponent
            visits += 1
    return series, visits


def census(bound):
    stats = Counter()
    omitted, visits = grouped(bound)
    a, stable = series_inputs(bound)
    assert a == stable ^ omitted
    inverse = product(1, 2*bound, bound)
    correction = product(omitted, 2*bound, bound)
    square = product(stable, 2*bound, bound)
    first = product(sum(1 << j for j in range(3, bound+1, 2)), 2*bound, bound)
    x = sum(1 << (i*i) for i in range(1, isqrt(bound)+1, 2))
    y = sum(1 << (5*i*i) for i in range(1, isqrt(bound//5)+1, 2))
    double = product(x ^ y, 2*bound, bound)
    single = product(y, 2*bound, bound)
    even = ((1 << (bound+2))-1)//3
    assert square == inverse & (even << 1)
    classes = {z: sum(1 << i for i in range(z, bound+1, 10)) for z in (4, 6)}
    powers = sum(1 << (1 << j) for j in range(2, bound.bit_length(), 2))
    for h in range(1, 7):
        stride = 4 << h
        radius = isqrt(8*bound+1)
        for w in range(1, stride, 4):
            ys = range(w-((radius+w)//stride)*stride, radius+1, stride)
            shifts = [(i*i-1)//8 for i in ys]
            if not shifts:
                continue
            parity = (w*w-1)//8 % 2
            stable_part = shifted(square, shifts, bound) & even
            assert stable_part == (shifted(inverse, shifts, bound) & even if parity else 0)
            if parity:
                stats["adverse stable bits"] += stable_part.bit_count()
                continue
            stats["masks"] += 1
            full = shifted(correction, shifts, bound)
            combined = shifted(double, shifts, bound)
            one = shifted(single, shifts, bound)
            for z, section in classes.items():
                assert (8*z) % 5 in (2, 3)
                allowed = [(i*i-1)//8 for i in ys if (8*z-i*i) % 5 in (2, 3)]
                actual = shifted(correction, allowed, bound)
                assert (actual ^ combined) & section == 0
                assert (actual ^ one) & section & powers == 0
                stats["section checks"] += section.bit_count()
                stats["power checks"] += (section & powers).bit_count()
                stats["unrestricted errors"] += ((actual ^ full) & section).bit_count()
                stats["first errors"] += ((actual ^ shifted(first, allowed, bound)) & section).bit_count()
                stats["single outside powers"] += ((actual ^ one) & section).bit_count()
                numerator = shifted(omitted, allowed, bound)
                stats["merged addresses"] += numerator.bit_count()
                stats["unmerged addresses"] += sum((omitted & ((1 << (bound-j+1))-1)).bit_count()
                                                    for j in allowed)
    print("Bound, raw terms, odd after grouping, tests", bound, visits,
          omitted.bit_count(), dict(stats))
    assert stats["adverse stable bits"] and stats["unrestricted errors"] and stats["first errors"]
    assert stats["merged addresses"] < stats["unmerged addresses"]


if __name__ == "__main__":
    for limit in (1024, 4096, 16384):
        census(limit)
