"""Numerical controls for the two smoothed Mellin sums and their corrections."""

from collections import Counter
from math import cos, erfc, exp, log, pi, sqrt

from flint import acb, arb, ctx
import numpy as np

from prime_norm_window_mellin import spectrum


def cutoff(y):
    return erfc(log(y)/2)/2


def contour_checks():
    """Compare a finite trapezoidal diagnostic to the independent L-function."""
    stats = Counter()
    step = 20
    p = arb.pi()
    worst = 0
    for t in (0, .75, 3, 7):
        s = acb(.5, t)
        scales = [arb(1)/8, (32**2+arb(t)**2).sqrt()/p, arb(128)]
        direct = [acb(0) for _ in scales]
        dual = [acb(0) for _ in scales]
        for j in range(-8*step, 8*step+1):
            z = acb(1, arb(j)/step)
            kernel = (z*z).exp()/(2*p*step*z)
            left = spectrum(s+z)*kernel
            w = s-z
            right = (p**(2*w-1))*(1-w).gamma()*w.rgamma()*spectrum(1-w)*kernel
            for i, n in enumerate(scales):
                power = n**z
                direct[i] += left*power
                dual[i] += right/power
        for n, left, right in zip(scales, direct, dual):
            pole = p*n**(1-s)*((1-s)**2).exp()/(1-s)
            error = left+right-pole-spectrum(s)
            worst = max(worst, float(abs(error).upper()))
            assert abs(error) < 1e-14
            stats["AFE"] += 1
            stats["wrong pole"] += int(abs(error+2*pole) > 1e-8)
            stats["missing dual"] += int(abs(error-right) > 1e-8)
    print("two sums", dict(stats), "peak residual", worst)


def kernel_checks():
    """Compare moving and fixed profiles to an integrated sharp Gaussian cutoff."""
    stats = Counter()
    worst = 0
    nodes, weights = np.polynomial.legendre.leggauss(72)
    for center, width in ((5, .4), (13, .14), (64, .05)):
        end = 24/width
        steps = 2048
        for shift in (-.75, 0, .5):
            r = shift*width
            x = center*exp(-r)
            factor = sqrt(center/x)/pi
            full = sqrt(center/x)*exp(-shift**2)/(sqrt(pi)*width)
            for fixed in (center/16, 16*center, None):
                def weight(t):
                    n = sqrt(32**2+t*t)/pi if fixed is None else fixed
                    return cutoff(n/x)

                def integrand(t):
                    return exp(-(width*t/2)**2)*cos(r*t)

                def primitive(t):
                    value = acb(width*t/2, -shift).erf().real
                    return sqrt(pi)*exp(-shift**2)*float(value)/width

                direct = residual = 0.
                for j in range(steps+1):
                    t = end*j/steps
                    term = factor*end/steps*integrand(t)
                    if j in (0, steps):
                        term /= 2
                    residual += term*weight(t)
                    direct += term*(1-weight(t))
                via_cut = primitive(end)*weight(end)
                if fixed is None:
                    # Interchange the cutoff average and Fourier integral.
                    for node, mass in zip(nodes, weights):
                        t = end*(1+node)/2
                        divisor = 32**2+t*t
                        u = log(sqrt(divisor)/(pi*x))/2
                        density = exp(-u*u)*t/(2*sqrt(pi)*divisor)
                        via_cut += end/2*mass*density*primitive(t)
                    stats["moving"] += 1
                else:
                    stats["fixed"] += 1
                error = max(abs(residual-factor*via_cut), abs(residual+direct-full))
                worst = max(worst, error)
                assert error < 2e-10
                stats["swapped"] += int(abs(direct-factor*via_cut) > 1e-6)
    print("profile integrals", dict(stats), "peak residual", worst)


def phase(t):
    return acb(.5, -t).gamma()*acb(.5, t).rgamma()


def gamma_checks():
    stats = Counter()
    worst = 0
    for t in (2, 8, 32, 512, 16384, 2**24):
        s = acb(.5, t)
        base = phase(t)
        for v in (-t, -t/2, -3, -1, -.25, 0, .25, 1, 3, t/2, t):
            z = acb(1, v)
            exact = (1-s+z).gamma()*(s-z).rgamma()/(base*arb(t)**(2*z))
            via_phase = (acb(t-v, .5)/t)**2*phase(t-v)/base*arb(t)**acb(0, -2*v)
            assert abs(exact-via_phase) < 1e-21
            first = 1j*z**2/t
            second = (z**3/3-z/12-z**4/2)/t**2
            error = exact-1-first-second
            scaled = abs(error)*t**3/(1+arb(abs(v)))**8
            assert scaled < 256
            worst = max(worst, float(scaled.upper()))
            stats["ratios"] += 1
            if t >= 512 and abs(v) <= 1:
                assert abs(error) < abs(error+2*first)
                assert abs(error) < abs(error+2*second)
                stats["both sign checks"] += 1
    print("gamma", dict(stats), "peak scaled remainder", worst)


if __name__ == "__main__":
    with ctx.workprec(120):
        contour_checks()
        kernel_checks()
        gamma_checks()
