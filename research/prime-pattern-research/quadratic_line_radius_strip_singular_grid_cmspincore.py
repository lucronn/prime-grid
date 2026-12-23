"""Simultaneous central projections, period controls and rectangular square sieve."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinlong import chi, reduced_basis, signed_root
from quadratic_line_radius_strip_singular_grid_cmspintheta import reduced


@cache
def period(delta, s):
    # Reduce successive powers of one prime above two, even at odd conductors.
    root = signed_root(s+1, delta)
    for j in range(1, s+1):
        form, _ = reduced(1 << j, root, (root*root+delta) >> (j+2))
        if form[0] == 1:
            return j
    raise AssertionError((delta, s))


def side(radius_sq, norm):
    return 1+isqrt((25*radius_sq-1)//norm)


def check_grid(cells, stats):
    for (height, delta, cutoff), points in cells.items():
        rho = signed_root(cutoff+3, delta)
        (a, b), (x, y) = reduced_basis(delta, 2, cutoff, rho)
        det = a*y-b*x
        first = side(delta << height, a*a+delta*b*b)
        second = side(delta << height, x*x+delta*y*y)
        assert first >= second
        h0, z0, _ = points[0]
        stats["mixed lengths"] += len({s for _, _, s in points}) > 1
        for h, z, s in points:
            u = (h-h0)*y-(z-z0)*x
            v = (z-z0)*a-(h-h0)*b
            assert u % det == v % det == 0
            i, j = u//det, v//det
            assert 2*abs(i) <= first and 2*abs(j) <= second
            stats["short-square misses"] += 2*abs(i) > second
            stats["covered"] += 1
    stats["grids"] += len(cells)


def centers(lengths):
    stats = Counter()
    labels = {}
    cells = {}
    for s in lengths:
        for half in product((-1, 1), repeat=s//2):
            word = half+(-1,)+half[::-1]
            trace, ax, bx = spin(half, True)
            g = gcd(ax, bx)
            a0, b0 = ax//g, bx//g
            delta = (a0*a0+5*b0*b0)//2
            assert delta % 8 == 7 and trace*trace+delta*g*g == 4 << s
            assert labels.setdefault((s, delta), (trace, g)) == (trace, g)
            least = next(d for d in range(1, s+1) if word[d:]+word[:d] == word)
            assert least == period(delta, s)
            stats["centers"] += 1
            stats["short"] += least < s
            stats["wrong period"] += least != period(delta*g*g, s)
            stats["full with content"] += g > 1 and least == s
            if g > 1 and least == s and "example" not in stats:
                print("Full-period example s, T, g, A, half", s, trace, g, delta, half)
                stats["example"] = 1
            for r in (1, 2, 3):
                height = s+2*r+2
                for outer in product((-1, 1), repeat=r):
                    t, a, b = spin(outer, False)
                    z = spin(outer[::-1]+half, True)[0]
                    dot = (a*a0+5*b*b0)//2
                    cross = (a*b0-b*a0)//8
                    assert 8*cross == a*b0-b*a0
                    assert t*trace-g*dot == (-2 if s == 1 else 2)*z
                    h = (delta*g*t+trace*dot)//2
                    if h % 4 == 3:
                        h = -h
                    assert h % 4 == 1
                    gap = (delta << height)-h*h-delta*z*z
                    assert gap == (80*cross*cross) << s
                    left = outer+outer[::-1]
                    assert (not cross) == (left+word == word+left)
                    stats["zero"] += not cross
                    stats["folds"] += 1
                    stats["unscaled failures"] += gap != (80*(g*cross)**2) << s
                    for cutoff in {s, s-2*(s//4)}:
                        rho = signed_root(cutoff+3, delta)
                        assert (h-rho*z) % (8 << cutoff) == 0
                        cells.setdefault((height, delta, cutoff), []).append((h, z, s))
    check_grid(cells, stats)
    print("Through", max(lengths), "signed labels", len(labels), dict(stats))


def folded_tents():
    # Check the horizontal zero frequency and removed real tangent rows separately.
    stats = Counter()
    for p, q in ((11, 13), (13, 17)):
        modulus = p*q
        for length in (1, modulus-1, modulus, modulus+1, 5*modulus+3):
            r = length % modulus
            at_zero = length+2*sum(range(length-modulus, 0, -modulus))
            assert modulus*at_zero-length*length == r*(modulus-r)
            assert r*(modulus-r) <= modulus*length
            stats["horizontal folds"] += 1
        for delta, height, dx, dy in ((7, 9, 1, 1), (15, 11, 1, 3), (23, 7, 2, 1)):
            norm = dx*dx+delta*dy*dy
            for z in range(-90, 91):
                disc = (norm << height)-(dx*z)**2
                if not disc:
                    stats["tangent"] += 1
                    assert all((delta << height)-dx*dx*u*u-delta*(z+dy*u)**2 <= 0
                               for u in range(-100, 101))
                    continue
                def value(u):
                    return 160*((delta << height)-dx*dx*u*u-delta*(z+dy*u)**2)
                product_sum = 1
                for prime in (p, q):
                    complete = sum(chi(value(u), prime) for u in range(prime))
                    if disc % prime:
                        assert abs(complete) <= 1
                    else:
                        stats["bad prime"] += 1
                    product_sum *= complete
                assert product_sum == sum(chi(value(u), p)*chi(value(u), q)
                                          for u in range(modulus))
                stats["complete rows"] += 1
    print("Rectangular controls", dict(stats))


def production():
    k = 166490646
    height = 2*k+3
    for width in (1180672, 2753536):
        d = k-width-1
        endpoints = set()
        for start, end in ((3, width//2), (width//2, width-1024)):
            endpoints.update((start, start+1, end-1, end))
        bounds = []
        for ell in sorted(endpoints):
            t = width-ell
            cutoff = k-width//2+2*ell+max(0, ell-width//2)+501
            b = t//2-160
            # Exponent bounds for the ceiling and product of the two tent sides.
            twice = height+ell-d-cutoff-4
            long_exp = (twice+1)//2
            area_exp = twice+1-ell//2
            total_exp = max(long_exp, area_exp)+6
            assert 1 <= cutoff+3-d and cutoff <= 2*k-1
            assert b >= 352 and ell < b*2**14 and height+ell+10 < b*2**20
            assert 2*(height+ell)+30 < b*2**21
            assert long_exp <= t-250 and 2*area_exp <= 3*t-999
            assert 2*total_exp <= 3*t-987 and total_exp < 4*b
            diagonal = 4+total_exp-(b-22)-(t-75)
            off = 8+2*b-(t-75)
            assert diagonal <= -232 and off <= -237
            bounds.append((diagonal, off))
        worst = list(map(max, zip(*bounds)))
        assert 5*width*sum(2.**value for value in worst) < 2.**-207
        print("Width, endpoints, worst exponents", width, len(endpoints), worst)


if __name__ == "__main__":
    centers(range(1, 12, 2))
    centers(range(13, 20, 2))
    folded_tents()
    production()
