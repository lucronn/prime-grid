"""Exact geometric cells, signed slots, finite orbits and price constants."""

from collections import Counter
from fractions import Fraction as F
from math import exp, gcd, isqrt, log

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import rectangle
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment import clips
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import LAST


def signed_slots():
    ceiling = 7+24*LAST
    stats = Counter()
    for d in (8, 16, 32, 64):
        size = 12*d
        known = {(h, t): (block, keep) for h, block, keep in clips(d) for t in keep}
        found = set()
        for height in range(1, size, 2):
            if height % 8 not in (1, 7):
                continue
            for t in range(2-height, height, 2):
                if t % 4 != 1 or 2*abs(t) >= height:
                    continue
                n = height*height-2*t*t
                if n % (2*d) != d-1 or n % 3 != 1:
                    continue
                if not size*size <= 16*n < 8*size*size:
                    continue
                w = F(t, height)
                u = F(2*n, size*size)
                h2 = size*size*u/(2*(1-2*w*w))
                h = isqrt(h2.numerator)
                assert h2.denominator == 1 and h*h == h2 and h*w == t
                lo, hi = rectangle(2*h//size, 1, 1)
                start = (lo if w > 0 else -hi)*size//4
                step = (hi-lo)*size//8
                j, offset = divmod(t-start, step)
                assert j in (0, 1)
                first = start+offset
                block = (first, first+step)
                keep = []
                for i, s in enumerate(block):
                    a = F((i-j)*step, size)
                    shifted = u-8*a*w*h/size-4*a*a
                    assert shifted*size*size == 2*(h*h-2*s*s)
                    if 2*abs(s) < h and F(1, 8) <= shifted < 1:
                        keep.append(s)
                if any(h*h-2*s*s > ceiling for s in keep):
                    continue
                assert known[h, t] == (block, keep)
                found.add((h, t))
                stats["positions"] += 1
                stats["other child"] += first != t
                stats["negative"] += t < 0
                for bits in (2, 4, 8):
                    scale = 1 << bits
                    assert scale*h//size == isqrt((h2*scale*scale)//(size*size))
                    assert scale*t//size == (scale*w*h)//size
                    assert 2*scale*n//(size*size) == scale*u//1
                    stats["prefix sets"] += 1
                    stats["ties"] += any(v.denominator == 1 for v in
                                          (scale*w, scale*u, F(scale*t, size), F(scale*h, size)))
        assert found == set(known)
    print("Positions", dict(stats))


def at_least(u, w, a, c):
    # u - 4a² - c >= 8aw sqrt(u / (2(1-2w²))). Square only like signs.
    lhs = u-4*a*a-c
    coeff = 8*a*w
    if lhs >= 0 > coeff:
        return True
    if coeff >= 0 > lhs:
        return False
    right_square = coeff*coeff*u/(2*(1-2*w*w))
    return lhs*lhs >= right_square if lhs >= 0 else lhs*lhs <= right_square


def mesh():
    stats = Counter()
    for size in (4, 8, 16, 32):
        coords = [F(i, size)-F(1, 2) for i in range(size+1)]
        for w in coords:
            # The exact derivative multiplied by log(g)/sqrt(2) lies in [1,2].
            assert 1 <= 1/(1-2*w*w) <= 2
        for a in (F(-1, 4), F(-1, 8), F(0), F(1, 8), F(1, 4)):
            for c in (F(1, 8), F(1, 2), F(1)):
                cuts = []
                for w in coords:
                    above = [at_least(F(i, size), w, a, c) for i in range(size+1)]
                    assert above == sorted(above)
                    cuts.append(above.count(False))
                    stats["corners"] += size+1
                assert cuts == sorted(cuts, reverse=a < 0)
                stats["graphs"] += 1
    print("Mesh", dict(stats))


def residues():
    stats = Counter()
    for q in (8, 16, 32, 64, 128, 256):
        expected = {(h, t) for h in range(1, q, 2) for t in range(1, q, 4)
                    if (h*h-2*t*t+1) % (2*q) == 0}
        orbit = set()
        h, t = 1, 1
        for _ in range(q//2):
            orbit.add((h, t))
            h, t = (3*h+4*t) % q, (2*h+3*t) % q
        assert (h, t) == (1, 1) and orbit == expected and len(orbit) == q//2
        assert not orbit.intersection((h, -t % q) for h, t in orbit)
        stats["unique"] += len(orbit)
        for h, t in orbit:
            assert (h*h-2*t*t-(h+q)**2+2*(t+q//2)**2) % (4*q) == 0
            stats["wrong conjugate"] += (h, -t % q) not in expected
    print("Orbits", dict(stats))


def price():
    groups = ((79, 53092), (44, 47662), (24, 43690), (12, 43690),
              (6, 43690), (3, 43690), (2, 32768), (1, 32768), (1, 32768))
    total = sum(m*n for m, n in groups)
    square = sum(m*n*n for m, n in groups)
    assert total == 8388518 and square < 4.14e11
    upper = 9*total/(4*.623*.127*332980839*.693147180)
    lower = 9*total/(4*.624*.128*333000000*.694)
    pairs = 2*(1.198/(.12715*.2159*39999960))**2*(square-total)
    variance = 63/4096
    false = variance**2/(variance**2+variance+1)
    assert upper < 1.04 and lower > 1.02 and pairs < 1
    assert false > .00023 and .00015544+1.04*.00006745555 < .000226
    assert log((110000000-2000000-512)/40000000) > .99
    assert log((110000000-2048-512)/2560) > 10
    print("Mass", total, square, "upper/lower", upper, lower, "pairs", pairs, "false", false)
    for f in (.5, .66):
        upper_hit = 1-exp(-(f+2**-35)*1.04*140/139)
        assert upper_hit < (.41 if f == .5 else .50)
        print("Slot-dependent cap", f, upper_hit)


def tiles():
    stats = Counter()
    for d in (16, 32, 64, 128):
        for q in (8, 16, 32, 64):
            if 2*q > d:
                continue
            cells = Counter()
            for h in range(1, 2*d, 2):
                if h % 8 not in (1, 7):
                    continue
                roots = [t for t in range(1, d//2, 4) if (h*h-2*t*t) % (2*d) == d-1]
                assert len(roots) == 1
                residue = (h % q, roots[0] % q)
                cells[residue, h % (2*q)] += 1
            assert len(cells) == q//2 and len({key[0] for key in cells}) == q//2
            assert set(cells.values()) == {d//q}
            stats["dyadic cells"] += len(cells)
            for wheel in (1, 5, 7):
                allowed = [(a, b) for a in range(3*wheel) for b in range(3*wheel)
                           if (a*a-2*b*b) % 3 == 1 and gcd(a*a-2*b*b, wheel) == 1]
                for (h0, t0), h1 in cells:
                    for a, b in allowed:
                        step_h = 6*wheel*q
                        step_t = 3*wheel*d//2
                        h = h1+2*q*((a-h1)*pow(2*q, -1, 3*wheel) % (3*wheel))
                        assert h % q == h0 and h % (3*wheel) == a
                        for height in (h, h+step_h):
                            square = (height*height-d+1)//2
                            t = next(v for v in range(t0, d//2, q) if (v*v-square) % d == 0)
                            t += d//2*((b-t)*pow(d//2, -1, 3*wheel) % (3*wheel))
                            assert t % q == t0 and t % (3*wheel) == b
                            assert (height*height-2*t*t) % (2*d) == d-1
                            assert 0 <= t < step_t
                            stats["CRT progressions"] += 1
                        assert step_h*step_t == 9*wheel*wheel*q*d
    print("Tiles", dict(stats))


if __name__ == "__main__":
    price()
    residues()
    signed_slots()
    mesh()
    tiles()
