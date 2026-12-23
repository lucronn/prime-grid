"""Signed-ring controls, selective omissions, and scalar checks on the large bounds."""

from fractions import Fraction
from math import fsum, log2

from flint import arb, ctx

from prime_norm_window_heat import count_signed
from prime_norm_window_ring import bessel_scale
from prime_norm_window_turns import H, WIDTHS


def signed_checks():
    """Aggregate at each index before dropping its largest absolute terms."""
    centers = (4093, 4177)
    counts = count_signed(5200)
    nearby = [n for n in range(3000, 5201) if counts[n] and n not in centers]
    shells = [k for k in range(1, 901) if counts[k]]
    p = arb.pi()
    basis = []
    for m in centers:
        for scale in (arb(1)/16, arb(1), arb(16)):
            a = scale/arb(m).root(3)
            delta = bessel_scale(2*p*m/a)

            def heat(n):
                root = arb(n*m).sqrt()
                return (p*(2*root-m-n)/a).exp()*bessel_scale(2*p*root/a)/delta

            def fourier(k):
                return a/delta*(-p*a*k).exp()*(2*p*arb(m*k).sqrt()).bessel_j(0)

            assert heat(m).contains(1)
            basis.append(([counts[n]*heat(n) for n in nearby],
                          [counts[k]*fourier(k) for k in shells], heat(centers[0])))

    def cancel(side):
        # At a common site, force a zero before normalizing the central value.
        second = basis[1][side]
        j = max(range(len(second)), key=lambda i: abs(second[i]))
        return (1, -basis[0][side][j]/second[j], 0, 0, 0, 0)

    def dropped(weights, side):
        total = []
        loose = []
        for column in zip(*(data[side] for data in basis)):
            terms = [a*b for a, b in zip(weights, column)]
            total.append(float(abs(sum(terms)).lower()))
            loose.append(sum(float(abs(term).upper()) for term in terms))
        return fsum(sorted(total, reverse=True)[8:]), fsum(loose)-fsum(total)

    trials = [(1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0),
              (3, -3, 1, 0, 0, 0), (-1, 3, -1, 1, -3, 1),
              (1, -4, 4, -1, 4, -4), cancel(0), cancel(1)]
    retained = []
    savings = []
    for trial in trials:
        center = sum(data[2]*w for data, w in zip(basis, trial))
        assert abs(center) > arb("0.00001")
        weights = [w/center for w in trial]
        assert sum(abs(w) for w in weights) < 2**24
        spatial, first = dropped(weights, 0)
        spectral, second = dropped(weights, 1)
        retained.append((spatial, spectral))
        savings.append(first+second)
    assert all(max(pair) > .25 for pair in retained)
    assert min(savings[3:]) > 0
    print("sampled remainders after eight deletions on each side",
          [(round(x, 4), round(y, 4)) for x, y in retained])


def derivative_checks():
    """Scale both coordinates by R and enclose all four radial derivatives."""
    # The small box has u/v within 1/1024 of 1.
    # Subdivide to avoid decorrelation in the fourth and fifth derivatives.
    for j in range(72):
        u = arb(arb(141+2*j)/200, arb(1)/200)
        ratio = arb("1 +/- 0.00098")
        v = u*ratio
        norm = (u*u+v*v).sqrt()
        coefficients = [v**2/norm**3, -3*u*v**2/norm**5,
                        3*v**2*u**2*(4-ratio**2)/norm**7,
                        15*u**3*v**2*(3*ratio**2-4)/norm**9]
        for order, value in enumerate(coefficients, 2):
            signed = (-1)**order*value
            assert signed > 2**-10 and signed < 2**10
    print("derivative boxes", 72*4)


def scales():
    d = H//2
    r0 = 55_364_000
    log_sites = 110_700_000
    ln2 = arb(2).log()
    y_ratio = ((3-H)*ln2+209_590_327*arb(3).log()).exp()
    h_max = 4_210_802*y_ratio/4
    assert h_max < arb(".003436")
    assert h_max*4*arb(1).exp()*315/151 < arb(".09")
    assert h_max/2/(2**28+1) > arb(2)**-40
    short = 6100+24+3*log_sites//4+4*28+30-H//4
    assert short < -16000
    assert (arb.pi()-3)*2**20 > 160
    log_interval_min = 20+(H-30)/3
    assert (log_sites+1740-log_interval_min)/2 < -14000
    assert 200+20+H/3+r0-d < -500
    assert d+1-4*r0 <= -200000
    assert 2*(r0-701)-8_000_000-r0 >= 47_362_598
    gram = -54_000
    for _ in range(3):
        gram = (max(1-30000, 2+gram)+1)/2
    assert gram < -3747
    loss = log2(12)+1400+log_sites/2+1.5*log2(1+2*r0*float(ln2)+log2(9))-r0
    assert loss < -12555
    print("h upper", float(h_max), "shell exponent", short,
          "Gram exponent", gram, "deletion exponent", loss)
    charge = (652_514_127+664_385_680)*Fraction(".0066899224")
    remaining = (365-75)*86400-3*3600-120-Fraction(sum(WIDTHS),1000)-charge
    assert int(remaining) == 16_226_733
    assert remaining*320*10**9*8 < 2**67
    print("T4 proof + replay hours", float(charge/3600),
          "one-bit list years exponent", log_sites-log2(320e9*8*365*86400))


if __name__ == "__main__":
    with ctx.workprec(112):
        signed_checks()
        derivative_checks()
        scales()
