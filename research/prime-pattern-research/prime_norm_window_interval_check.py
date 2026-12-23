"""Independent arc, cardinal-interpolation and precision checks."""

from collections import Counter
from math import comb, factorial

from flint import acb, arb, ctx
from numpy.polynomial.legendre import leggauss

from prime_norm_window_comb import subset_sums
from prime_norm_window_intervals import coefficients, differences
from prime_norm_window_moments_grid import theta
from prime_norm_window_turns import H, WIDTHS


def binomial(t, degree):
    value = acb(1)
    for i in range(degree):
        value *= (t-i)/(i+1)
    return value


def arcs(d, b, values):
    """Jump polynomials at all ten knots, including the three trailing zeros."""
    right = [sum(v*comb(2*d-1, i-j) for i, v in enumerate(values) if i >= j)
             for j in range(len(values))]
    knots = []
    for sign in (-1, 1):
        for i in range(5):
            start = sign*d+(i-2)*b+2
            polyval = [acb(0)]*(len(values)+4)
            polyval[3] = acb(".5")
            if sign < 0:
                for j, value in enumerate(values):
                    polyval[4+j] += value
            else:
                # Translate binom(x+4,j+4) to the common origin x+3.
                for j, value in enumerate(right):
                    polyval[4+j] -= value
                    polyval[3+j] -= value
            knots.append((start, [p*((-1)**i*comb(4, i)) for p in polyval]))
    return knots


def jump(knot, t):
    start, polynomial = knot
    return sum(p*binomial(t-start+3, j) for j, p in enumerate(polynomial) if not p.is_zero())


def contour():
    """Compare the full sum, nine bulk arcs and ten combined edge integrals."""
    d, b, period = 9, 3, 64
    pi = arb.pi()
    values = differences(d, (pi/13).sin()**2, 2)
    knots = arcs(d, b, values)
    degree = d+2*(b-1)
    weights = coefficients(d, b, values)
    scale = sum(weights)
    assert len(knots) == 10 and knots[-1][0] == degree+4
    for k in range(-degree, degree+5):
        sample = sum(jump(node, acb(k)) for node in knots if node[0] <= k)
        expected = weights[k+degree] if k <= degree else 0
        assert (sample-expected).contains(0)

    def input_at(v):
        s = v/period
        return theta(s)*((13*s).exp()-(29*s).exp())

    ref = sum(w*input_at(acb(6, 2*pi*k)) for k, w in enumerate(weights, -degree))/scale
    nodes, masses = leggauss(22)
    bulk = edge = acb(0)
    for i in range(9):
        for k in range(knots[i][0], knots[i+1][0]):
            for node, mass in zip(nodes, masses):
                t = k+float(node)/2
                v = acb(3, 2*pi*t)
                argument = (v-6)/acb(0, 2*pi)
                poly = sum(jump(item, argument) for item in knots[:i+1])/scale
                bulk += float(mass)*poly*input_at(v)/(2*(1-(v-6).exp()))
    for knot in knots:
        angle = pi*(2*knot[0]-1)
        for left in range(3, 91, 2):
            for node, mass in zip(nodes, masses):
                v = acb(arb(left+1)+float(node), angle)
                argument = (v-6)/acb(0, 2*pi)
                # Upper minus lower at a common edge is the negative jump.
                edge -= float(mass)*jump(knot, argument)*input_at(v)/(1+(v.real-6).exp())
    edge /= acb(0, 2*pi)*scale
    residual = abs(bulk+edge-ref)
    assert residual < 1e-9 and abs(edge) > 1e-6
    print("nine arcs", "combined edge", float(abs(edge)), "finite error", float(residual))


def cardinal():
    """Compare direct squared-sinc interpolation with geometric Fourier coefficients."""
    stats = Counter()
    for degree in (1, 2, 3, 4, 5):
        length = 4 << degree
        rate = (arb(8)/length).exp()
        weights = [subset_sums(rate*acb(-2*arb(k)/length).exp_pi_i(), degree)
                   for k in range(length)]
        for t in (arb(-1), arb(0), arb(1)/7, arb(length)/8+arb(".25"),
                  arb(length)/4-2, arb(length)-arb(".375")):
            values = []
            for j in range(length):
                v = (t-j)/length
                if v.sin_pi().is_zero():
                    kernel = arb(1)
                else:
                    kernel = ((t-j).sin_pi()/(length*v.sin_pi()))**2
                values.append(kernel)
            assert (sum(values)-1).contains(0)
            for bit in range(degree+1):
                direct = sum(rate**j*values[j] for j in range(2**degree-1)
                             if not bit or (j+1) & (1 << (bit-1)))
                via_series = sum((length-abs(k))*weights[k % length][bit]*
                                 acb(2*k*t/length).exp_pi_i()
                                 for k in range(1-length, length))/length**2
                assert abs(direct-via_series) < arb(2)**-110
                stats["responses"] += 1
    print("cardinal", dict(stats))


def bounds():
    gap = 4_210_802
    two = arb(2)
    ln2 = two.log()
    pi = arb.pi()
    assert sum(4*(n+1) for n in WIDTHS) == 2**25
    assert 4*gap == 8*1451**2 and 1451**2 < 8_552_724 < 1451**3
    assert arb(110)**514/factorial(514)*2 < two**-405
    assert 64*pi/arb(gap).sqrt() < .1
    assert (arb(".1").cosh()*arb(".000001").cosh()**4) < arb("1.006")
    assert pi*3/(4*gap) < arb(".000001")
    assert 2*(-32*pi).exp()*arb("1.006") + two**-380 < two**-144
    assert two**-160/arb(gap-1).sqrt() < two**-171
    assert arb(-256).exp() < two**-369
    assert arb(2)**144*2**6*2**(25+30+2)*two**-369 < two**-161
    assert (2**23*2**30*4*(two**-171+two**-192)+two**-161)*67 < two**-108
    assert 2*H*ln2 < 2**29
    assert (H+1)*ln2 < 2**28
    assert H-28 > 20000
    # Truncating the Poisson kernel on the positive half-plane.
    assert 2*2**23*2**32*arb(-4096/5+96*ln2).exp() < two**-970
    # The cubic gate needs only a bounded final contraction after amplification.
    assert 27436 < 27648
    assert (arb(3)/4)**1024 < two**-424
    assert 6*3**34 < 2**57
    for bit in range(24):
        x = two**(-bit-1)
        for _ in range(bit):
            x = (19*x-16*x**3)/8
        assert x > arb(3)/8
        for _ in range(11):
            x = (3*x-x**3)/2
        assert abs(1-x) < two**-420
    print("tail allowance <2^-405; combined gate bound <2^-108")


if __name__ == "__main__":
    with ctx.workprec(146):
        contour()
    with ctx.workprec(640):
        cardinal()
        bounds()
