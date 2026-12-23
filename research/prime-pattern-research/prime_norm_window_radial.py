"""Radial summation checks for the guarded binary square."""

from collections import Counter
from math import factorial, isqrt

from flint import acb, arb, ctx

from prime_norm_window_heat import H, count_signed
from prime_norm_window_turns import WIDTHS


def lorentzian(m, eps, k):
    """Two-dimensional Fourier coefficient at squared frequency k."""
    pi = arb.pi()
    if not k:
        return pi*eps*(pi-(eps/m).atan())
    root = acb(-m, -eps).sqrt()
    return 2*pi*eps*(2*pi*arb(k).sqrt()*root).bessel_k(0).imag


def bessel_tail(m, eps, length):
    # Every lattice point outside the Euclidean disk has radius > length.
    # Count a unit annulus by a square of side 2(j+1)+1.
    ratio = (-2*arb.pi()*acb(-m, -eps).sqrt().real).exp()
    return 25*arb.pi()*eps*ratio**length*(length+1)**2*(1+ratio)/(1-ratio)**3


def direct_box(m, eps, length):
    signed = arb(0)
    for x in range(length+1):
        for y in range(x+1):
            weight = (1 if x == 0 else 4) if y == 0 or x == y else 8
            d = x*x+y*y-m
            signed += weight*eps**2/(d*d+eps**2)
    assert length*length > 2*m
    return signed, 16*eps**2/length**2


def cotangent(m, eps, length):
    value = arb(0)
    for x in range(length+1):
        z = acb(x*x-m, -eps).sqrt()
        value += (1+(x != 0))*eps*(arb.pi()/(z*(arb.pi()*z).tanh())).imag
    return value


def dual_controls():
    stats = Counter()
    radii = count_signed(60**2)
    for m, size in ((5, 2), (13, 3), (21, 4), (37, 4), (61, 6)):
        eps = arb(size)
        length = 60
        tail = bessel_tail(m, eps, length)
        assert tail < arb(2)**-50
        dc = lorentzian(m, eps, 0)
        total = plain = dc
        norm = abs(dc)
        for k, multiplicity in enumerate(radii[1:], 1):
            if not multiplicity:
                continue
            value = lorentzian(m, eps, k)
            total += multiplicity*value
            plain += value
            norm += multiplicity*abs(value)
            stats["shells"] += 1
            stats["vectors"] += multiplicity
        direct, remainder = direct_box(m, eps, 192)
        column = cotangent(m, eps, 192)
        assert direct-tail < total < direct+remainder+tail
        assert column-tail < total < column+remainder+tail
        assert abs(total-column) < remainder
        assert norm > abs(total)
        stats["omitted multiplicity"] += abs(total-plain) > remainder+tail
        stats["wrong sign"] += abs(total-(2*dc-total)) > remainder+tail
        stats["wrong poles"] += abs(total/2-direct) > remainder+tail
        stats["panels"] += 1
    assert min(stats.values()) > 0
    print("Poisson", dict(stats))


def profile(s, signed):
    y = 1-s*s
    return y**3*(1-9*s*s) if signed else y**3


def moment(j, signed):
    coeff = (1, -3, 3, -1)
    result = arb(0)
    if j % 2 == 0:
        for i, weight in enumerate(coeff):
            result += arb(2*weight)/(j+2*i+1)
            if signed:
                result -= arb(18*weight)/(j+2*i+3)
    return result


def transform(m, k, width, signed, skew=False):
    """Finite Bessel primitive at each end of a piecewise polynomial."""
    if k == 0:
        return arb.pi()*width*moment(0, signed)
    result = arb(0)
    freq = arb.pi()*arb(k).sqrt()
    coeff = {3: 8, 4: -12, 5: 6, 6: -1}
    for sign in (-1, 1):
        radius = arb(m+sign*width).sqrt()
        # Write f(sign-z/width) as a polynomial in z.
        degree = 8 if signed else 6+int(skew)
        for j in range(3, degree+1):
            c = coeff.get(j, 0)
            if signed:
                c = -8*c+18*coeff.get(j-1, 0)-9*coeff.get(j-2, 0)
            elif skew:
                c += sign*(c-coeff.get(j-1, 0))
            factor = arb(sign*c*sign**j)/width**j
            integral = factorial(j)*(radius/freq)**(j+1)*(2*freq*radius).bessel_j(j+1)
            result += factor*integral
    return arb.pi()*result


def quadrature(m, k, width, signed):
    def integrand(z, analytic):
        radius = (m+width*z).sqrt(analytic=analytic)
        return profile(z, signed)*(2*arb.pi()*arb(k).sqrt()*radius).bessel_j(0)
    return (arb.pi()*width*acb.integral(integrand, -1, 1)).real


def compact_controls():
    stats = Counter()
    with ctx.workprec(100):
        for signed in (False, True):
            if signed:
                assert moment(0, signed).contains(0)
            for m, w in ((5, 1), (13, 2)):
                for k in (0, 1, 2, 5):
                    fast = transform(m, k, w, signed)
                    enclosed = quadrature(m, k, w, signed)
                    assert fast.overlaps(enclosed) and enclosed.rad() < arb(2)**-35
                    stats["integrals"] += 1
                    stats["zero mean visible"] += signed and k and abs(fast) > arb(2)**-16
    assert stats["zero mean visible"]
    print("compact", dict(stats))


def amplitude(t, width, signed):
    # Use this only for |2πt width|<3. The exponential Taylor remainder
    # inside the integral is at most 3^96/96! times |profile|.
    a = 2*arb.pi()*t*width
    assert abs(a) < 3
    value = sum((-1)**j*a**(2*j)*moment(2*j, signed)/factorial(2*j) for j in range(48))
    return width*value


def leading_controls():
    stats = Counter()
    with ctx.workprec(288):
        for exponent in (20, 28, 40):
            base = 1 << exponent
            for signed in (False, True):
                for offset in (3, 5, 7, 13, 37, 77):
                    m = base*base+offset
                    k = (base//4)**2+offset
                    root = arb(m).sqrt()
                    freq = arb(k).sqrt()
                    t = freq/(2*root)
                    actual = transform(m, k, 2, signed)*(root*freq).sqrt()
                    main = (2*freq*root-arb(1)/4).cos_pi()*amplitude(t, 2, signed)
                    assert abs(actual-main) < arb(256)/m
                    stats["asymptotic"] += 1
                    wrong = (2*freq*root).cos_pi()*amplitude(t, 2, signed)
                    stats["wrong angle"] += abs(actual-wrong) > arb(1)/10000
                    eps = arb(1)/16
                    smooth = lorentzian(m, eps, k)*(root*freq).sqrt()
                    envelope = arb.pi()*eps*(-2*arb.pi()*eps*t).exp()
                    assert abs(smooth-(2*freq*root-arb(1)/4).cos_pi()*envelope) < arb(256)/m
                    stats["smooth"] += 1
                    if not signed:
                        # f(u)=(1+u)(1-u²)^3 has a nonzero imaginary transform.
                        a = 4*arb.pi()*t
                        odd = sum((-1)**j*a**(2*j+1)*moment(2*j+2, False)/factorial(2*j+1)
                                  for j in range(48))
                        correction = 2*odd*(2*freq*root-arb(1)/4).sin_pi()
                        skewed = transform(m, k, 2, False, skew=True)*(root*freq).sqrt()
                        assert abs(skewed-(main-correction)) < arb(512)/m
                        stats["wrong conjugation"] += abs(skewed-(main+correction)) > arb(1)/10000
    assert stats["wrong angle"] and stats["wrong conjugation"]
    print("leading", dict(stats))


def box_controls():
    """Check the Gram expansion on finite boxes. Small boxes may fail the physical bound."""
    stats = Counter()
    for base in (127, 512, 4096):
        for gap in (0, 1, base, base**2//7):
            roots = [arb(base**2+i*gap).sqrt() for i in (0, 1, 2)]
            amps = [arb(1), arb(-2), arb(1)]
            diagonal = sum(x*x for x in amps)/2
            energy = expanded = arb(0)
            for x in range(17, 33):
                for y in range(17, 33):
                    rho = arb(x*x+y*y).sqrt()
                    angles = [2*rho*r-arb(1)/4 for r in roots]
                    wave = sum(u*v.cos_pi() for u, v in zip(amps, angles))
                    energy += wave*wave
                    for i in range(3):
                        for j in range(3):
                            term = (angles[i]-angles[j]).cos_pi()+(angles[i]+angles[j]).cos_pi()
                            expanded += amps[i]*amps[j]*term/2
                    stats["points"] += 1
            assert abs(energy-expanded) < arb(2)**-60, (base, gap, energy, expanded)
            if gap == 0:
                assert energy.contains(0)
                stats["duplicates cancel"] += 1
            elif gap == 1:
                stats["close failures"] += energy < 128*diagonal
            else:
                stats["separated pass"] += energy >= 128*diagonal
    assert all(stats[k] for k in ("duplicates cancel", "close failures", "separated pass"))
    print("cosine boxes", dict(stats))


def physical():
    h = H//2
    assert H == 2*h and sum(WIDTHS) < 2**23
    assert 158730940-h-1 > -8000000
    # The second-derivative bound needs both lambda small and L² lambda large.
    assert 2*(h-1800)-8000000-(h+205)-30 > 100000000
    assert -10000+215+20 < -9500
    assert 4096+2*215+20-h < -2000000
    assert 2*(h-1800)+h-10000-2*(h+205)-30 > 100000000
    assert 2*(h-1800)-2*202-3-115-(h+103) > h-5000
    assert 67+6030+2000-h//2 < -83000000
    assert 23000000 < h-5001
    print("log2 lower absolute sum", h-5000)


if __name__ == "__main__":
    with ctx.workprec(160):
        dual_controls()
        compact_controls()
        leading_controls()
        box_controls()
        physical()
