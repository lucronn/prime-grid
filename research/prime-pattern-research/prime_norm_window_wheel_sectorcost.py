"""Small angular bounds and exhaustive low-word controls for sector selection."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, cos, floor, isqrt, lcm, pi, prod, sin, sqrt

from prime_norm_window_wheel_bandpilot import coefficients, norm
from prime_norm_window_wheel_harmoniclimit import determinant
from prime_norm_window_wheel_singleton import sieve_square


def jets():
    # Derivatives by rotating each harmonic, compared to the exact determinant.
    tested = 0
    for a, b, radius in product(range(1, 9), range(-8, 9), (1, 3)):
        x, y = (a*a-b*b)*radius, 2*a*b*radius
        v, w = x*x-y*y, 2*x*y
        columns = []
        for _ in range(4):
            x, y = -y, x
            v, w = -2*w, 2*v
            columns.append([x, y, v, w])
        assert abs(determinant(columns)) == 72*(x*x+y*y)**3
        tested += 1
    # 4 cos(theta)-cos(2 theta) has a third-order stationary derivative at 0.
    assert [4*row[0]-row[2] for row in
            ((0, 1, 0, 2), (-1, 0, -4, 0), (0, -1, 0, -8), (1, 0, 16, 0))] == [0, 0, 0, -12]
    terms = [1]
    for j, expected in enumerate((1, 6, 28, 96)):
        # (z d/dz - 2) on the basis z^i P^(i)(z).
        bound = sum(abs(c)*prod(range(5-i, 5)) for i, c in enumerate(terms))
        assert bound == expected
        terms = [(i-2)*c+(terms[i-1] if i else 0)
                 for i, c in enumerate(terms)]+[terms[-1]]
    print("jet determinants", tested, "factor bounds", 1, 6, 28, 96)


def trig_range(func, start, end, first, radius):
    points = [start, end]
    points.extend(first+j*pi for j in range(ceil((start-first)/pi),
                                              floor((end-first)/pi)+1))
    values = [r*func(t) for r in (radius, 1) for t in points]
    return min(values), max(values)


def local_box(start, end, radius):
    x = trig_range(sin, start, end, pi/2, radius)
    a, b = trig_range(cos, start, end, 0, radius)
    y = 1-b, 1-a
    cross = [u*v for u, v in product(x, y)]
    # The fifth coordinate is the squared radius, counted separately.
    return (x[1]-x[0])*(y[1]-y[0])*(max(cross)-min(cross))*(y[1]**2-y[0]**2)


def patch_prices():
    for cells in (16, 64, 256, 1024, 4096):
        radius = sqrt(1-1/(16*cells**2))
        prices = []
        for bases in (1, isqrt(cells), cells):
            width = 2*pi/cells
            volumes = [local_box(-pi/bases+j*width, -pi/bases+(j+1)*width, radius)
                       for j in range(cells//bases)]
            # The lift determinant from harmonic coordinates to this box is 1/4.
            total = 4*bases*sum(volumes)
            scaled = total*cells**3*bases**6
            assert 1 < scaled < 10**7
            prices.append(round(scaled, 3))
            # R grows by K, U falls by K. Ignoring the high period loses K^2.
            charged = F(cells**9, cells**3*bases**6)
            assert charged == (cells//bases)**6
            if bases == cells:
                assert charged == 1 and charged/cells**2 < 1
        print("normalized patch volumes", cells, *prices)


def extended_carries():
    count = 0
    for u, r, words in ((16, 4, range(16)), (32, 4, range(32)),
                        (256, 16, (0, 7, 103, 255))):
        start = 3*u*u+7
        for word in words:
            _, (ox, oz, p, q, s, t) = coefficients(u, word, start)
            size = 8
            while size <= r*r:
                histogram = Counter()
                for x, y in product(range(size), repeat=2):
                    value = norm(ox+u*(p*x+s*y), oz+u*(q*x+t*y))-start
                    assert value % (u*u) == 0
                    histogram[(value//(u*u)) % size] += 1
                assert len(histogram) == size and set(histogram.values()) == {size}
                count += size
                size *= 2
    print("extended classes", count)


def marginals():
    checked = 0
    for u in (16, 32):
        r, wheel, period = 4, 5, 7
        for size, h, slope, rank in product((8, 16), range(16), range(period), range(5)):
            if h >= size:
                continue
            start = 3*u**2+7+u*u*h
            counts, fixed = Counter(), Counter()
            for carry, unit, intercept in product(range(r*r//size), range(1, wheel),
                                                   range(period)):
                base = start+carry*size*u*u
                shift = ((unit-17-72*base)*pow(72*(u*r)**2, -1, wheel)) % wheel
                high = shift+wheel*((intercept+slope*rank) % period)
                index = carry+r*r//size*high
                counts[index] += 1
                if intercept == 0:
                    fixed[index] += 1
            support = {t for t in range(r*r*wheel*period//size)
                       if (17+72*(start+size*u*u*t)) % wheel}
            assert set(counts) == support and set(counts.values()) == {1}
            assert set(fixed) < support and len(fixed)*period == len(support)
            checked += 1
    print("conditional distributions and fixed-intercept failures", checked)


def windows(x, y, shift):
    return (abs(x*x+2*x*y+y-shift) <= 17,
            abs(y*y-x*y-2*x+shift) <= 13)


def line_checks():
    maximum = 0
    for shift, fixed, vertical in product(range(8), range(-20, 21), (False, True)):
        line = []
        for free in range(-40, 41):
            x, y = (fixed, free) if vertical else (free, fixed)
            line.append(any(windows(x, y, shift)) and 2 <= x*x+3*y*y < 300)
        changes = sum(a != b for a, b in zip(line, line[1:]))
        assert changes <= 2*28
        maximum = max(maximum, changes)
    print("line checks", 8*41*2, "max variation", maximum)


def energy(poly, x, y):
    return sum(a*b for a, b in zip(poly, (1, x, y, x*x, x*y, y*y)))


def exact_sites(u, weights):
    start = 3*u*u+7
    modulus = 16*5*7
    limit = start+modulus*u*u
    radius = isqrt(limit)+1
    direct = set()
    for z in range(-radius, radius+1):
        for x in range(u):
            if (norm(x, z)-start) % u == 0:
                break
        for horizontal in range(x-((radius+x)//u)*u, radius+1, u):
            value = norm(horizontal, z)
            if start <= value < limit and (value-start) % (u*u) == 0:
                direct.add((horizontal, z))

    seen = set()
    raw = Counter()
    stats = Counter()
    for word in range(u):
        poly, (ox, oz, p, q, s, t) = coefficients(u, word, start)
        carries = Counter(energy(poly, x, y) % 8 for x, y in product(range(8), repeat=2))
        assert carries == Counter({h: 8 for h in range(8)})
        stats["classes"] += len(carries)
        # The inverse map divides by U^2 after subtracting the origin.
        xbound = ((radius+abs(ox))*abs(t)+(radius+abs(oz))*abs(s))//u**2
        ybound = ((radius+abs(ox))*abs(q)+(radius+abs(oz))*abs(p))//u**2
        for x, y in product(range(-xbound, xbound+1), range(-ybound, ybound+1)):
            e = energy(poly, x, y)
            if not 0 <= e < modulus:
                continue
            horizontal, vertical = ox+u*(p*x+s*y), oz+u*(q*x+t*y)
            assert norm(horizontal, vertical) == start+u*u*e
            seen.add((horizontal, vertical))
            flags = windows(x, y, (word+e % 8) % 8)
            if any(flags):
                raw[17+72*(start+u*u*e)] += 1
                stats["selected"] += 1
                stats["overlap"] += all(flags)
    assert seen == direct
    stats["sites"] = len(seen)
    primes = [n for n in raw if all(n % d for d in range(2, isqrt(n)+1))]
    assert all(raw[n] == 1 for n in primes)
    stats["selected primes"] = len(primes)
    square = sum(count*sum(w for d, w in weights.items() if n % d == 0)**2
                 for n, count in raw.items())
    levels = {lcm(d, e) for d, e in product(weights, repeat=2)}
    divisible = {m: sum(count for n, count in raw.items() if n % m == 0) for m in levels}
    expanded = sum(w*v*divisible[lcm(d, e)] for d, w in weights.items()
                   for e, v in weights.items())
    assert square == expanded and square >= len(primes)
    assert stats["overlap"] and 0 < len(primes) < stats["selected"] < len(seen)
    print("direct and reduced", u, dict(stats), "sieve square", float(square))


def physical():
    z = 3_000_000
    for k in (0, 1, 1_000_000, 6_900_000):
        n = 110730928-2*k
        b = 11073092+k
        low = 110730935-b
        omitted = n-2*48402919-3
        assert omitted >= 125087 and n-1-48402919 >= 48528008
        assert 2*b <= low < 110730963 < 2*low and 2*low+3 < 221459963
        # Base-two rounding budget, including constants and harmonic sums.
        assert 4*z <= 3*b and 1+z < 2**22
        slack = 3*b//2-3*k-2*z-44-24
        extra = 259000
        assert 2*low+3+extra < 221459963 and 3+extra <= 2*b
        assert 2*(3+extra+2*z) <= 3*b
        assert slack-extra-24 > 500
        print("k, n, b, log U, omitted bits, error bits", k, n, b, low, omitted, slack)
    overall = F(9834280*3*10289, 1000)/(z*F(6931, 10000)-4)
    assert overall < 146 and overall/292 < F(1, 2)
    print("union coefficient", float(overall), "at 1/300", float(overall/300),
          "at 1/292", float(overall/292))


if __name__ == "__main__":
    jets()
    patch_prices()
    marginals()
    extended_carries()
    line_checks()
    weights = sieve_square(41, 1)
    for size in (16, 32):
        exact_sites(size, weights)
    physical()
