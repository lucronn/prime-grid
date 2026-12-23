"""Check the geometric and exponent bounds for moving prime queries."""

from collections import Counter
from fractions import Fraction
from math import ceil, cos, gcd, hypot, sin, sqrt


def union_length(intervals):
    end = 0.0
    length = 0.0
    for lo, hi in sorted(intervals):
        length += max(0, hi-max(lo, end))
        end = max(end, hi)
    return length


def slice_interval(axis, center, d, z, radius, cap):
    """Take one v section of the band at the real level z²."""
    lo, hi = center-radius, center+radius
    if axis == "u":
        vertex = z*sqrt(d/2)
        if hi < vertex:
            return 0.0, 0.0
        lo = sqrt(max(0, 2*max(lo, vertex)**2-d*z*z))
        hi = sqrt(max(0, 2*hi**2-d*z*z))
    return max(0, min(cap, lo)), max(0, min(cap, hi))


def slices():
    counts = Counter()
    for d, x, radius in ((1, 256, 1), (2, 512, 2), (7, 512, 1),
                         (17, 4096, 1), (47, 8192, 1)):
        vertex = sqrt(d/2)
        v_max = 2*x/sqrt(d)
        rays = (("u", vertex, 0), ("u", vertex, 0), ("v", .5/sqrt(d), 0),
                ("u", vertex+3*radius/x, 0), ("v", 0, 0))
        for level in range(32, 65):
            z = level*x/64
            queries = rays+(("u", vertex-.25, x/6), ("v", -.125, x/10),
                            ("u", vertex+3, -2*x), ("v", 3, -2*x))
            w = sqrt(len(queries)*radius*x*sqrt(d))
            intervals = []
            for axis, factor, offset in queries:
                lo, hi = slice_interval(axis, factor*z+offset, d, z, radius, v_max)
                upper = max(0, hi-max(w, lo))
                assert upper <= 8*radius*x*sqrt(d)/w+1e-6
                intervals.append((lo, hi))
                counts["upper nonempty"] += upper > 0
                counts["empty"] += hi == lo
            assert union_length(intervals) <= 9*w
            counts["mixed"] += 1
            for (axis, factor, _), (lo, hi) in zip(rays, intervals):
                if lo > sqrt(2/d)*z:
                    continue
                q = min(sqrt(2/d), (lo+hi)/(2*z))
                value = sqrt((d+q*q)/2) if axis == "u" else q
                if lo != hi and hi <= sqrt(2/d)*z:
                    assert abs(value-factor) <= 2*radius/x+1e-9
                    counts["ray hits"] += 1
            counts["fixed width fails"] += intervals[0][1] > 4*radius
        bands = [slice_interval(axis, factor, d, 1, 2*radius/x, sqrt(2/d))
                 for axis, factor, _ in rays]
        assert union_length(bands)**2 <= 16*sqrt(d)*len(rays)*2*radius/x
    assert all(counts.values())
    print("Moving slices", dict(counts))


def chord_checks():
    # Each parameterized conic below has speed and tangent-turn rate ≤ 4.
    arcs = (
        lambda t: (cos(t), sin(t), -sin(t), cos(t)),
        lambda t: (t, t*t, 1, 2*t),
        lambda t: (t, 1/(1+t), 1, -1/(1+t)**2),
        lambda t: (1, t, 0, 1),
    )
    checked = curved = 0
    for order in (1, 3, 13, 32):
        parts = 4*order
        for arc in arcs:
            for index in range(parts):
                x, y, dx, dy = arc(index/parts)
                speed = hypot(dx, dy)
                end_x, end_y, _, _ = arc((index+1)/parts)
                for step in range(9):
                    t = step/8
                    px, py, _, _ = arc((index+t)/parts)
                    chord_x = x+t*(end_x-x)
                    chord_y = y+t*(end_y-y)
                    curved += hypot(px-chord_x, py-chord_y) > 1e-9
                    for xx, yy in ((px, py), (chord_x, chord_y)):
                        assert abs((xx-x)*dx+(yy-y)*dy) <= speed/order+1e-11
                        assert abs((xx-x)*dy-(yy-y)*dx) <= speed/order**2+1e-11
                        checked += 1
    assert curved > 0
    print("Chord strip inclusions, points away from chord", checked, curved)


def tilted_boxes():
    counts = Counter()
    # a=alpha/20, c=gamma/20, with an exact Pythagorean rotation.
    for d, slope in ((1, 0), (2, 0), (7, 3), (14, 4), (47, 7), (142, 12)):
        assert (slope*slope-2) % d == 0
        for co, si, den in ((1, 0, 1), (3, 4, 5), (5, -12, 13), (20, 21, 29)):
            assert co*co+si*si == den*den
            for alpha, gamma in ((1, 400), (60, 120), (148, 349), (1, 709)):
                reach = (alpha+gamma+19)//20
                bins = Counter()
                for k in range(-reach, reach+1):
                    first = -((reach-slope*k)//d)
                    last = (reach+slope*k)//d
                    for h in range(first, last+1):
                        if h == k == 0:
                            continue
                        z = d*h-slope*k
                        assert 2*(z*z+k*k) >= d
                        if (20*abs(co*z+si*k) <= den*alpha and
                                20*abs(co*k-si*z) <= den*gamma):
                            bins[gcd(h, k, 30)] += 1
                for g in (1, 2, 3, 5, 6, 10, 15, 30):
                    hits = sum(n for common, n in bins.items() if common % g == 0)
                    area = Fraction(16*alpha*gamma, 400*d*g*g)
                    excess = max(0, hits-area)
                    assert excess**2*d*g*g <= Fraction(100*gamma*gamma, 400)
                    counts["bounds"] += 1
                    counts["area fails"] += hits > area
                    counts["rotated area fails"] += hits > area and si != 0
                    counts["empty"] += hits == 0
    assert all(counts.values())
    print("Tilted boxes", dict(counts))


def exponents():
    x, radius, count = 166_096_418, 85_000_000, 2_356_679
    lo, hi = 167_758_314, 167_758_329
    assert 48_402_916+7_355_253+6*25+112_000_000 >= lo
    assert 48_402_919+7_355_254+6*26+112_000_000 <= hi
    assert x+5+5000 < lo and (lo-112_000_000)//4 > count//2+5000
    assert 10+7*(2*x+1) < 10*2**28
    omega = 13_416_000
    assert 25*2_063_689+2*x+1-48_402_916 < 25*omega
    area, error = 2*x-lo, count+ceil(Fraction(hi, 2))
    assert x+radius-lo < error
    mixed_area = Fraction(3*x+radius, 2)-lo
    mesh = 26_066_226
    assert area-2*mesh == error+mesh == 112_302_070
    common = 300+23+65_536-164_344_589
    for name, cap in (("offsets", 51_900_000), ("rays", 53_800_000)):
        terms = [mixed_area+Fraction(3*cap, 4)+112, cap+error+omega]
        if name == "offsets":
            terms.append(cap+area-2*mesh+4)
        result = max(terms)+common
        assert result < -30_000
        print(name, "term exponents, net bound", terms, result)
    cap = 77_900_000
    full = Fraction(2*x+2*count, 3)
    terms = (Fraction(3*(cap+error)+area, 4)+112,
             full+Fraction(2*cap+28*8, 3), error-56_000_000+omega+cap)
    assert max(terms)+common < -30_000
    print("v only, term exponents, net bound", terms, max(terms)+common)


if __name__ == "__main__":
    slices()
    chord_checks()
    tilted_boxes()
    exponents()
