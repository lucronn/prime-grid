"""Polynomial pieces, shifted endpoint evaluation and independent theta contours."""

from collections import Counter
from math import comb, factorial

from flint import acb, arb, ctx
from numpy.polynomial.legendre import leggauss

from prime_norm_window_dolph import window
from prime_norm_window_moments_grid import theta


def differences(d, eta, order):
    """Newton coefficients starting at 1-d, by a closed binomial transform."""
    assert 1 <= order <= d
    out = [arb(0)]*(2*order-1)
    for r in range(order):
        scale = d*eta**(r+1)/(r+1)
        for j in range(r, 2*r+1):
            out[j] += (-1)**(j-r)*scale*comb(j, r)*comb(2*d-2-j, 2*r-j)
    return out


def fourth_prefix(d, coeff):
    """Return the interior polynomial and the right cubic as a single evaluator."""
    length = 2*d-1
    moments = [sum(c*comb(length, j+r+1) for j, c in enumerate(coeff))
               for r in range(4)]

    def prefix(v):
        if v < -d:
            return arb(0)
        value = arb(comb(v+d+3, 3))/2
        if v < d:
            return value+sum(c*comb(v+d+3, j+4) for j, c in enumerate(coeff))
        value += arb(comb(v-d+3, 3))/2
        return value+sum(moments[r]*comb(v-d+4, 3-r) for r in range(4))
    return prefix


def coefficients(d, b, coeff):
    prefix = fourth_prefix(d, coeff)
    degree = d+2*(b-1)
    return [sum((-1)**i*comb(4, i)*prefix(k+2*(b-1)-i*b) for i in range(5))
            for k in range(-degree, degree+1)]


def endpoint_eval(z, d, b, coeff, atoms=True):
    """Two reflected rational tails. No loop over the angles or their knots."""
    total = acb(0)
    for v in (z, 1/z):
        ratio = v/(1-v)
        series = acb(0)
        for c in reversed(coeff):
            series = series*ratio+c
        total += v**(-d)*(ratio*series+(arb(".5") if atoms else 0))
    return total*z**(-2*(b-1))*((1-z**b)/(b*(1-z)))**4


def check_pieces():
    stats = Counter()
    for d, b in ((1, 1), (4, 2), (9, 3), (31, 5), (64, 13)):
        eta = (arb.pi()/47).sin()**2
        for order in sorted({1, min(3, d), d}):
            coeff = differences(d, eta, order)
            w = coefficients(d, b, coeff)
            degree = d+2*(b-1)
            mass = sum(eta**l*comb(2*d, 2*l) for l in range(order+1))
            assert (sum(w)-mass*b**4).contains(0)
            for k, value in enumerate(w):
                assert value > 0 and value.overlaps(w[-1-k])
            if order == d:
                streamed = list(window(d, b, eta, 140))
                for value, expected in zip(w, streamed):
                    assert abs(2*value-arb(expected)/2**140) < arb(2)**-80
                    stats["independent weights"] += 1
            for h in (0, 1, -1, 5, 46, 49, 91):
                z = (-2*arb.pi()*acb(1, h)/191).exp()
                reference = sum(value*z**(k-degree) for k, value in enumerate(w))/b**4
                exact = endpoint_eval(z, d, b, coeff)
                assert abs(exact-reference) < arb(2)**-130
                stats["endpoints"] += 1
                if h == 0:
                    assert abs(exact-endpoint_eval(z, d, b, coeff, False)) > .5
                    stats["omitted atoms"] += 1
    print("pieces", dict(stats))


def scaled_limit(order, gap):
    """d^(j+1) times each difference for fixed d/P=16/G as 1/P tends to zero."""
    coeff = [arb(0)]*(2*order-1)
    power = (16*arb.pi())**2
    for r in range(order):
        base = power**(r+1)/(r+1)
        for j in range(r, 2*r+1):
            s = 2*r-j
            coeff[j] += (-1)**(j-r)*base*comb(j, r)*2**s/factorial(s)

    def evaluate(h):
        v = 2*arb.pi()*acb(1, h)/gap
        endpoint = acb(0)
        for t in (16*v, -16*v):
            series = acb(0)
            for c in reversed(coeff):
                series = (series+c)/t
            endpoint += t.exp()*(series+arb(".5"))
        bfactor = 3*v/8
        return endpoint*(bfactor.sinh()/bfactor)**4
    return evaluate


def check_limit():
    gap = 4_210_802
    evaluate = scaled_limit(256, gap)
    stats = Counter()
    pi = arb.pi()
    largest = 0.
    for h in (0, 1, gap-1, gap, gap+1, 2*gap, 4*gap, 17*gap+3):
        v = pi*acb(1, h)/gap
        # Independent entire cosine transform continued to a shifted argument.
        expected = (32*pi*(1+(v/pi)**2).sqrt()).cosh()*(3*v/4).sinh()**4/(3*v/4)**4
        value = evaluate(h)
        assert abs(value-expected) < arb(2)**-370
        largest = max(largest, float(abs(value-expected).upper()))
        stats["profiles"] += 1
    assert abs(evaluate(gap)/evaluate(0)) < arb(2)**-144
    print("scaled limit", dict(stats), "max midpoint-plus-radius error", largest)


def contour_checks():
    """Numerical finite-path comparison with the original modular samples."""
    stats = Counter()
    pi = arb.pi()
    nodes, weights = leggauss(24)
    worst = 0.
    for period, begin, end, labels in ((48, -2, 1, ((13, 1),)),
                                       (80, -1, 3, ((13, 1), (37, -1)))):
        for polynomial in ((1,), (1, 2), (3, -1, 1)):
            def integrand(v):
                s = v/period
                index = (v-6)/acb(0, 2*pi)
                p = sum(c*index**j for j, c in enumerate(polynomial))
                return theta(s)*p*sum(w*(s*m).exp() for m, w in labels)

            reference = sum(integrand(acb(6, 2*pi*k)) for k in range(begin, end+1))
            vertical = acb(0)
            upper = acb(0, pi*(2*end+1))
            lower = acb(0, pi*(2*begin-1))
            for k in range(begin, end+1):
                for node, mass in zip(nodes, weights):
                    v = acb(3, 2*pi*(k+float(node)/2))
                    vertical += float(mass)/2*integrand(v)/(1-(v-6).exp())
            edges = acb(0)
            for left in range(3, 91, 2):
                for node, mass in zip(nodes, weights):
                    x = arb(left+1)+float(node)
                    edges += float(mass)*(integrand(x+upper)-integrand(x+lower))/(1+(x-6).exp())
            edges /= acb(0, 2*pi)
            residual = abs(vertical+edges-reference)
            worst = max(worst, float(residual.upper()))
            assert residual < 1e-9
            stats["rectangles"] += 1
            stats["missing edges"] += int(abs(vertical-reference) > 1e-4)
            stats["reversed edges"] += int(abs(vertical-edges-reference) > 1e-4)
    print("contour", dict(stats), "peak finite residual", worst)


if __name__ == "__main__":
    with ctx.workprec(1300):
        check_pieces()
    with ctx.workprec(14000):
        check_limit()
    with ctx.workprec(116):
        contour_checks()
