"""Independent finite controls for the angular count and the dyadic selectors."""

from cmath import exp, pi
from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn import LABELS, conic_points, fold, multiply, norm, primitive, signed


def fourier():
    stats = Counter()
    for bits in (5, 7, 9):
        height = 1 << bits
        side = 1 << ((bits+1)//2)
        j = height//(2*side)
        roots = [exp(2j*pi*k/height) for k in range(height)]
        limit = height//2 if bits < 9 else 16
        for residue in (height-1, height//2-1):
            points = [(a, b) for a in range(1, height, 2) for b in range(1, height, 2)
                      if norm(a, b) % height == residue]
            charts = []
            for r in range(1, side, 2):
                for s in range(1, side, 2):
                    offset, rem = divmod(residue-norm(r, s), 2*side)
                    if rem:
                        continue
                    x = offset*pow(r, -1, j) % j
                    charts.append((r, s, r+side*x))
            assert len(charts)*4*j == len(points)
            for u, v in product(range(-limit, limit), repeat=2):
                actual = sum(roots[(u*a+v*b) % height] for a, b in points)
                selected = [roots[(u*a+v*s) % height] for r, s, a in charts
                            if u % 2 == 0 and (v*r-6*u*s) % (2*j) == 0]
                assert abs(actual-4*j*sum(selected)) < 1e-7
                common = gcd(u, v, height)
                assert len(selected) <= 32*common
                assert (4*j*len(selected))**2 <= 64**2*height*common**2
                stats["frequencies"] += 1
                stats["active"] += abs(actual) > 0.5
                stats["cancellations"] += bool(selected) and abs(actual) < 0.5
    print("Complete sums", dict(stats))


def separation():
    stats = Counter()
    for bits in (5, 7, 9):
        height = 1 << bits
        radius = 8*height
        for k in range(bits+4):
            low = 1 << k
            directions = [(c*c-6*d*d, 2*c*d, m)
                          for m in range(low, 2*low) for c, d in primitive(m)]
            assert len(directions) <= 4*low
            for band in (1, 2, 4):
                freq = [(u, v) for u, v in product(range(1-2*band, 2*band), repeat=2)
                        if max(abs(u), abs(v)) >= band and gcd(u, v) == 1]
                for multiple in (1, 2, 3):
                    pairs = 0
                    for real, imag, m in directions:
                        for u, v in freq:
                            if 2*multiple*radius*abs(u*real+v*imag) > height*m:
                                continue
                            pairs += 1
                            if (2*multiple*(-6*u*imag+v*real))**2*radius > (height*m)**2*low:
                                continue
                            assert (multiple*max(abs(u), abs(v)))**2*radius <= 4*height**2*low
                            stats["in support"] += 1
                    assert pairs*radius*multiple <= 512*(
                        min(low, band**2)*radius*multiple+low*band*height)
                    stats["direction-frequency shells"] += 1
                    stats["near perpendicular"] += pairs
    print("Angles", dict(stats))


def sector(z):
    x, y = z
    first = multiply(z, (7, 6 if 6*y*y > x*x else -6))
    plus = multiply(first, (385, 1))
    answer = plus if plus[1] % 4 == 0 else multiply(first, (385, -1))
    assert answer[1] % 4 == 0
    return fold(answer)


def inside(z, tangent):
    a, b = z
    low, high = sorted((a*a, 6*b*b))
    return high*(100000-tangent)**2 < low*(100000+tangent)**2


def selectors():
    stats = Counter()
    multiplier = norm(7, 6)*norm(385, 1)
    divisors = list(signed(conic_points(multiplier)))
    for n in (7, 31, 55, 79, 127, 175, 511):
        if gcd(n, multiplier) != 1:
            continue
        source = set(conic_points(n))
        target = set()
        for w in conic_points(n*multiplier):
            if w[1] % 4:
                continue
            assert inside(w, 54630) == inside(w, 54631)
            if not inside(w, 54630):
                continue
            stats["window"] += 1
            possible = set()
            for gamma in divisors:
                x, y = multiply(w, gamma)
                if x % multiplier == y % multiplier == 0:
                    possible.add(fold((x//multiplier, y//multiplier)))
            assert len(possible) == 1
            z = possible.pop()
            assert z in source
            if sector(z) == w:
                target.add(z)
            else:
                stats["extra"] += 1
        assert source == target
        stats["recovered"] += len(target)
    for ell in (1, 2, 3):
        scale = 7**((1 << ell)-1)
        for n in LABELS:
            count = sum(y % (2 << ell) == 0 for _, y in conic_points(n*scale))
            expected = len(list(conic_points(n)))
            if n % 7:
                assert count == expected
                stats["coprime"] += 1
            else:
                stats["shared seven failures"] += count != expected
    print("Selectors", dict(stats))


def binary():
    stats = Counter()
    for ell in range(1, 9):
        factors = [(3, 1 << (t-1)) for t in range(1, ell+1)]
        if ell % 2:
            factors[0] = (1, 1)
        scale = prod(3+2**(2*t-1) for t in range(1, ell+1))
        if ell % 2:
            scale = scale//5*7
        words = set()
        divisor = 3**(ell//2)
        for signs in product((-1, 1), repeat=ell):
            z = (1, 0)
            for sign, (c, d) in zip(signs, factors):
                z = multiply(z, (c, sign*d))
            a, b = z
            assert a % divisor == b % divisor == 0
            word = a//divisor, b//divisor
            assert norm(*word) == scale and scale % 24 == 7
            words.add(word)
        for n in LABELS:
            for z in conic_points(n):
                values = {multiply(z, word)[1] % (2 << ell) for word in words}
                assert values == set(range(0, 2 << ell, 2))
                stats["source grids"] += 1
                stats["flips"] += len(words)
    print("Sign grids", dict(stats))


def cutoffs():
    # Outward rational bounds, with upper square roots rounded to a whole unit.
    length = 221490596
    assert 153525580*10**8 < length*69314718 < length*69314719 < 153525585*10**8
    for t, lower in ((2**27, 19296944), (153478000, 35829)):
        assert (153525580-t-1-lower)*100 > 94*(isqrt(t)+1)
    assert 19296944 > 136*141889
    assert 153538000-153525585-38 > (isqrt(153538000)+1)*94/100
    n, t = 2**27, 155200000
    assert (t-n)*100000 > 7249*(t+n)
    assert n*11452-(4*(isqrt(n)+1)+2)*10000 > 153659700*10000
    variance = 56000000
    moment = 15*variance**3+25*19**2*variance**2+19**4*variance
    assert moment+1 < 264*10**22
    assert 3296000*70*10**8 < (332981292-33)*69314718
    print("Full-row and character cutoffs verified")


if __name__ == "__main__":
    fourier()
    separation()
    selectors()
    binary()
    cutoffs()
