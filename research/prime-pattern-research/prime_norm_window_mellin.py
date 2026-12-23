"""Certified Mellin quadrature and recovery for isolated two-square marks."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from random import Random

from flint import acb, arb, ctx, dirichlet_char

from prime_norm_window_heat import Row, count_signed, select, word
from prime_norm_window_turns import positive, trial


CHI = dirichlet_char(4, 3)
B0 = F(151, 315)
PERIOD_BITS = 14
TOYS = {5: 20, 13: 20, 21: 84, 29: 42, 37: 150, 45: 48,
        61: 86, 77: 108, 85: 114, 93: 126}


def real(x):
    return arb(x.numerator)/x.denominator


def spline(y):
    """Eight convolved unit intervals as an exact piecewise polynomial."""
    if abs(y) >= 4:
        return F(0)
    return sum((-1)**k*comb(8, k)*max(0, y+4-k)**7 for k in range(9))/factorial(7)


def stencil(d, y):
    return sum((-1)**abs(j)*comb(2*d, d+j)*spline(y-4*j)
               for j in range(-d, d+1))/(B0*comb(2*d, d))


def spectrum(s):
    return 4*s.zeta()*s.dirichlet_l(CHI)


def reflected(s):
    scale = ((2*s-1)*arb.pi().log()).exp()
    return scale*(1-s).gamma()*s.rgamma()*spectrum(1-s)


def response(s, m, h, d):
    z = (s-1)*h
    tilt = (-4*(2*z).sinh()**2)**d/comb(2*d, d) if d else acb(1)
    return (s*arb(m).log()).exp()*h/real(B0)*(z*1j/2).sinc()**8*tilt


def profiles():
    stats = Counter()
    assert spline(F(0)) == B0
    for d in (0, 1, 2, 5, 8):
        assert stencil(d, F(0)) == 1
        for j in range(2*d):
            assert sum((-1)**abs(i)*comb(2*d, d+i)*i**j for i in range(-d, d+1)) == 0
            stats["moments"] += 1
        for n in range(1, 33):
            y = F(n*(d+1), 8)
            assert abs(stencil(d, y)) <= 1
            assert stencil(d, y) == stencil(d, -y)
            stats["points"] += 1
        for s in (acb(.5, 2), acb(2, -5), acb(1, 8)):
            h = arb(1)/20
            explicit = response(s, 13, h, 0)*sum((-1)**abs(j)*comb(2*d, d+j)*
                       (4*h*j*(s-1)).exp() for j in range(-d, d+1))/comb(2*d, d)
            assert abs(explicit-response(s, 13, h, d)) < arb(2)**-50
            stats["stencils"] += 1
        if d:
            for k in range(1, 12):
                s = acb(1, k*arb.pi()*10)
                assert abs(response(s, 13, arb(1)/20, d)) < arb(2)**-75
                stats["commensurate zeros"] += 1
    print("profile", dict(stats))


def contours():
    stats = Counter()
    for line in (-1.5, -.25, .5, 1.25, 2):
        for t in (.25, 1, 3.5, 16, 128, 1024):
            s = acb(line, t)
            value = spectrum(s)
            check = reflected(s)
            assert abs(value-check) < arb(2)**-45
            stats["reflections"] += 1
            stats["wrong direction"] += int(abs(check.conjugate()-value) > .01)
    for d in (0, 1):
        h = arb(1)/(20*(1+d))
        height = arb(7)/4

        def integrate(start, stop):
            def integrand(s, analytic):
                stats["integrand calls"] += 1
                return spectrum(s)*response(s, 13, h, d)
            result = acb.integral(integrand, start, stop, abs_tol=1e-10, rel_tol=1e-11)
            assert result.real.rad() < 1e-7 and result.imag.rad() < 1e-7
            return result

        edges = {s: integrate(acb(s), acb(s, height)).imag/arb.pi() for s in (-.25, .5, 2)}
        lower_half = integrate(acb(-.25, height), acb(.5, height))
        upper_half = integrate(acb(.5, height), acb(2, height))
        pole = response(acb(1), 13, h, d).real*arb.pi()
        assert (edges[.5]-edges[-.25]-lower_half.imag/arb.pi()).contains(0)
        assert (edges[2]-edges[.5]-upper_half.imag/arb.pi()-pole).contains(0)
        assert abs(edges[2]-edges[-.25]-pole) > 1e-6
        assert pole.contains(0) if d else pole > 1
        stats["half rectangles"] += 2
        print("finite contour", d, "critical", edges[.5], "right", edges[2], "pole", pole)
    print("functional equation", dict(stats))


def certified_grid():
    """Vertical line at two. Bound both the aliases and the omitted grid tail."""
    stats = Counter()
    scale = 1 << PERIOD_BITS
    period = arb(scale).log()
    step = 2*arb.pi()/period
    hist = count_signed(160)
    values = {}

    @lru_cache(None)
    def node(k):
        stats["shared heights"] += 1
        return spectrum(acb(2, k*step))

    for d, m in [(0, m) for m in TOYS]+[(1, m) for m in (5, 13, 21, 29, 45)]:
        h = arb(1)/(TOYS[m]*(d+1))
        width = 4*(d+1)*h
        assert width <= arb(1)/4
        assert m*width.exp() < len(hist)
        for n, count in enumerate(hist[1:], 1):
            if count and n != m:
                assert abs((arb(n)/m).log()) > width
        alias = 9*(2*width).exp()*m/(scale-1)
        multiplier = (4*(2*h).cosh()**2)**d/comb(2*d, d)
        tail = 2/period*h*m**2/real(B0)*8*multiplier*(2*(h/2).cosh()/(h*step))**8/7
        limit = 128
        while tail/limit**7 > arb(1)/8:
            limit += 32
        assert alias+tail/limit**7 < arb(1)/4
        angle = step*arb(m).log()
        total = arb(0)
        for k in range(limit+1):
            phase = acb(0, k*angle).exp()
            a = acb(h, k*step*h)
            kernel = (1j*a/2).sinc()**8
            if d:
                kernel *= -2*(2*a).sinh()**2
            total += (1+int(k != 0))*(node(k)*kernel*phase).real
            if k == 4:
                short = total*h*m**2/(real(B0)*period)
            stats["weighted heights"] += 1
        result = total*h*m**2/(real(B0)*period)
        error = alias+tail/limit**7
        assert result.rad() < arb(1)/1000
        integer = (result+arb(0, error)).unique_fmpz()
        assert integer is not None and int(integer) == hist[m] == 8*positive(m, 4)
        values[m] = int(integer)//8
        stats["panels"] += 1
        stats["short failed"] += int(abs(short-hist[m]) > .5)
        stats["zero"] += int(integer == 0)
        stats["multiple"] += int(integer > 8)
        stats["largest cutoff"] = max(stats["largest cutoff"], limit)
    print("certified", dict(stats))
    return values


def recovery(values):
    stats = Counter()
    rng = Random(441)
    rows = [Row(start, step, 2) for start in TOYS for step in range(8, 48, 8)
            if start+step in TOYS and start+2*step in TOYS]
    for _ in range(120):
        panel = [rng.choice(rows), Row(rng.choice(list(values)), 8, 1),
                 Row(rng.choice(list(values)), 8, 1)]
        labels = word(panel, 4)
        packed = sum(values[m]*weight for m, weight in labels)
        direct = sum(positive(m, 4)*weight for m, weight in labels)
        i, n = select(panel, packed, 4)
        assert (i, n) == select(panel, direct, 4)
        stats["row "+str(i+1)] += 1
        stats["duplicate panels"] += int(len(set(m for m, w in labels)) < len(labels))
        if n:
            stats["prime" if trial(n) else "reject"] += 1
        else:
            stats["empty"] += 1
    assert stats["reject"] and stats["empty"]
    print("recovery", dict(stats))


if __name__ == "__main__":
    with ctx.workprec(96):
        profiles()
        contours()
        recovery(certified_grid())
