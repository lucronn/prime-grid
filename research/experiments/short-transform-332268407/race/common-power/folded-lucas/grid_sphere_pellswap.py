"""Compute signed Pell histograms by visiting horizontal bands without z labels."""
from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx

from grid_record_pellstrip import mul
from grid_sphere_pellfilter import difference, literal_counts, sphere
from grid_sphere_scalefold import unit
from grid_translate_family import B, R


def horizontal(k, h):
    """The four rows 1+(2i+1)P. Recover each acceptable point from x alone."""
    height = 1 << k
    modulus = 1 << h
    period = modulus//8
    radius = 2*height**2
    step_a, step_b = unit(period)
    floor = radius
    p, q = 3, 2
    counts = Counter()
    proposals = bands = 0
    accepted = set()
    while floor < (step_a+2*step_b)*radius:
        while q*height < floor:
            p, q = mul((p, q), (3, 2))
        stride = q*(modulus//4)
        inverse = pow(p, -1, stride)
        bands += 1
        # The integer s = p*y-q*x is positive and less than 7*height.
        for sign in (1, -1):
            first = (sign*q*(1+period)*inverse) % stride
            for s in range(1, 7*height):
                first += inverse
                if first >= stride:
                    first -= stride
                for y in range(first, 2*floor, stride):
                    proposals += 1
                    x = (p*y-s)//q
                    if x <= radius or not floor <= x < 2*floor or (x-y) % 4 != 1:
                        continue
                    rest = x*x+radius-2*y*y
                    if not 0 < rest < radius or rest % 3 == 0:
                        continue
                    if isqrt(rest)**2 != rest or gcd(x, y) != 1:
                        continue
                    if step_a*x-2*step_b*y > radius:
                        continue
                    assert y == 1+isqrt(x*x//2) and x not in accepted
                    accepted.add(x)
                    counts[sign*x % modulus] += 1
        floor *= 2
    return counts, proposals, bands, accepted


def flip(z, y):
    """Conjugate the complete factor above 3 in z+y√−2, up to signs."""
    sign = 1 if (z-y) % 3 == 0 else -1
    norm = z*z+2*y*y
    while norm % 3 == 0:
        z, y = -z+4*sign*y, -y-2*sign*z
        assert z % 3 == y % 3 == 0
        z, y = z//3, y//3
        norm //= 3
    return abs(z), abs(y)


def unrestricted_checks():
    tested = points = fixed = 0
    for k in range(3, 7):
        height = 1 << k
        for x in range(1, height*height//2+5, 2):
            norm = x*x+2*height*height
            count = 0
            for y in range(1, isqrt(norm//2)+1):
                z = isqrt(norm-2*y*y)
                if z % 3 == 0 or z*z+2*y*y != norm:
                    continue
                a, b = flip(z, y)
                assert a % 3 and a*a+2*b*b == norm and flip(a, b) == (z, y)
                fixed += (a, b) == (z, y)
                count += 1
            assert count % 2 == (x == height*height//2-1)
            tested += 1
            points += count
    assert fixed == 4
    print("Unrestricted x rows, representations, fixed points", tested, points, fixed)


def check_neighbors(xs, height):
    """Try every positive rational rescaling and additive error through eight."""
    bound = 8
    tested = 0
    for x in xs:
        if x <= 8*bound**3*height**2:
            continue
        for p in range(1, bound+1):
            for q in range(1, bound+1):
                start = (q*x-bound+p-1)//p
                for other in range(start, (q*x+bound)//p+1):
                    tested += 1
                    y = 1+isqrt(other*other//2)
                    if 0 < 2*y*y-other*other < 2*height**2 and gcd(other, y) == 1:
                        assert other == x
    return tested


def checks():
    for k, h in ((4, 6), (5, 6), (6, 8), (7, 8), (8, 10)):
        counts, work, bands, xs = horizontal(k, h)
        points = [p for _, pairs in sphere(k) for p in pairs]
        reference = literal_counts(points, h)[h]
        period = 1 << (h-3)
        rows = [1+i*period for i in (1, 3, 5, 7)]
        assert set(counts) <= set(rows)
        assert all(counts[w] == reference[w] for w in rows)
        print("k, h, bands, proposals, counts, parities", k, h, bands, work,
              [counts[w] for w in rows], [difference(counts.__getitem__, w, h) % 2
                                         for w in rows[:2]])
        height = 1 << k
        for x in xs:
            y = 1+isqrt(x*x//2)
            z = isqrt(x*x+2*height*height-2*y*y)
            opposite, _ = flip(z, y)
            assert opposite*opposite > 2*height*height
        if (k, h) == (7, 8):
            print("Nearby integer coordinates checked", check_neighbors(xs, height))


def spacing():
    """Check the exact stride and point sizes from both signed classes."""
    k, h = 15, 16
    height = 1 << k
    modulus = 1 << h
    period = modulus//8
    stride = 1 << (h//2-2)
    step = unit(stride)
    total = short = 0
    for j in (3, 5):
        z = 1+period*j
        assert z % 3 and z*z < 2*height*height
        point = z, height
        for _ in range(period//stride):
            x, y = point
            signed = x if x % 4 == 1 else -x
            assert (signed-z) % (modulus//4) == 0 and y % (2*stride) == 0
            total += 1
            short += abs(x) <= 1 << stride
            point = mul(point, step)
        a, b = z, height
        for i in range(period):
            signed = a if a % 4 == 1 else -a
            assert ((signed-z) % (modulus//4) == 0) == (i % stride == 0)
            a, b = (3*a+4*b) % modulus, (2*a+3*b) % modulus
    assert short == 2
    print("Selected positions and short exceptions", total, short)
    d = (R+3)//2
    assert R+3 == 2*d and (d-1, d-2) == (83_048_197, 83_048_196)
    assert 3+2*(R+B) < 1 << 30 and d-4 > 30
    print("Full-size logarithms of selected count and spacing", d-1, d-2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    unrestricted_checks()
    checks()
    spacing()
    print("CPU seconds", round(process_time()-started, 4))
