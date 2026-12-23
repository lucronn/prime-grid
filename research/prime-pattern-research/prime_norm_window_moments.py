"""Interval replays for the theta derivatives and their reflected Laguerre sums."""

from collections import Counter
from math import factorial

from flint import acb, arb, ctx

from prime_norm_window_heat import count_signed
from prime_norm_window_ring import band_counts, bessel_scale
from prime_norm_window_turns import positive


def ceil(x):
    return int(x.ceil().unique_fmpz())


def laguerre_reader(m, j, stats):
    """Recover one exact coefficient from its neighbors and a signed dual sum."""
    q = arb(j)/m
    pi = arb.pi()
    mass = (-arb(j)).exp()*arb(j)**j/factorial(j)
    scale = pi/(q*mass)
    bits = 38
    target = bits*arb(2).log()
    dual_cap = ceil(4*q/pi**2*(target+(scale*(1+(4*q/pi).sqrt())**2).log()))
    direct_cap = max(4*m, ceil(8/q*(target+2*(1+(8*pi/q).sqrt()).log())))
    spatial = arb(0)
    dual = scale
    tail = (scale*(-pi**2*dual_cap/(4*q)).exp()*(1+(4*q/pi).sqrt())**2
            +(-q*direct_cap/8).exp()*(1+(8*pi/q).sqrt())**2)
    assert tail < arb(2)**(1-bits)
    for n, hits in enumerate(count_signed(direct_cap)):
        if not hits or not n or n == m:
            continue
        spatial += hits*(j*(arb(n)/m).log()-q*(n-m)).exp()
        stats["neighbors"] += 1
    for k, hits in enumerate(count_signed(dual_cap)):
        if not k or not hits:
            continue
        x = pi**2*k/q
        term = (-x).exp()*x.laguerre_l(j)
        assert abs(term) <= (-x/2).exp()
        dual += scale*hits*term
        stats["Laguerre evaluations"] += 1
        stats["negative"] += int(term < 0)
    total = dual-spatial+arb(0, tail)
    assert total.rad() < arb(1)/16
    result = total.unique_fmpz()
    assert result is not None and int(result) == 8*positive(m, 4)
    stats["certified"] += 1
    stats["zero"] += int(result == 0)
    stats["omitted k=0 breaks"] += int(abs(total-scale-result) > .5)
    if j % 2:
        stats["odd orders"] += 1
        stats["wrong sign breaks"] += int(abs(-dual-spatial-result) > .5)


def decimation():
    """Evaluate both exact residue filters independently of the truncated series."""
    stats = Counter()
    pi = arb.pi()
    worst = 0.
    for m, q, stride in ((13, 3, 2), (37, 4, 3), (61, 5, 4)):
        z = arb(m*q)
        delta = bessel_scale(2*z)
        for residue in range(stride):
            powers = [(acb(arb(r)/stride).exp_pi_i(),
                       acb(-arb(2*r*residue)/stride).exp_pi_i())
                      for r in range(stride)]
            for n in (0, 1, m-1, m, m+1, 2*m):
                t = arb(q*n)
                direct = sum(w*(2*(z*t).sqrt()*u).bessel_i(0) for u, w in powers)
                direct *= (-z-t).exp()/delta
                x = pi**2*n/q
                dual = sum(w*(z*(u*u-1)-x).exp()*(2*(z*x).sqrt()*u).bessel_j(0)
                           for u, w in powers)/delta
                a = b = arb(0)
                # Sum the independent power series up to a negligible Poisson tail.
                last = 2*m*q+160
                for j in range(residue, last+1, stride):
                    weight = stride*(-z).exp()*z**j/factorial(j)/delta
                    a += weight*(-t).exp()*t**j/factorial(j)
                    b += weight*(-x).exp()*x.laguerre_l(j)
                bound = stride/delta*(-z+last*(1+(z/last).log())).exp()
                assert abs(direct-a) < bound and abs(dual-b) < bound
                worst = max(worst, float(bound.upper()))
                stats["residue pairs"] += 1
                if n == m:
                    stats["central aliases"] += int(abs(direct-1) > arb(2)**-500)
    print("fixed rate", dict(stats), "maximum Chernoff allowance", worst)


def matching():
    """Check direct signed and absolute differences in the central annulus."""
    for bits in (12, 18, 24, 30):
        m = 2**bits+13
        q = arb(m).root(3)
        z = m*q
        j = int((z/2+arb(".5")).floor().unique_fmpz())
        rate = arb(j)/m
        delta = bessel_scale(2*z)
        width = ceil(8*m*(arb(m).log()/z).sqrt())
        hist = band_counts(m, width, Counter(), False)
        error = signed = arb(0)
        for n, hits in hist.items():
            t = q*n
            h = (-(t.sqrt()-z.sqrt())**2).exp()*bessel_scale(2*(z*t).sqrt())/delta
            moment = (j*(arb(n)/m).log()-rate*(n-m)).exp()
            error += hits*abs(moment-h)
            signed += hits*(moment-h)
        assert error < 1
        print("curvature", bits, j, len(hist), "direct absolute", float(error),
              "direct signed", float(signed), "sampled span", width)


if __name__ == "__main__":
    stats = Counter()
    with ctx.workprec(1536):
        for center in (5, 13, 21, 29, 37, 45, 61, 69, 77, 85, 93, 101, 117, 125):
            j = int(((arb(center).root(3)*center+1)/2).floor().unique_fmpz())
            laguerre_reader(center, j, stats)
        assert stats["negative"] and stats["odd orders"] == stats["wrong sign breaks"]
        print("high derivative", dict(stats))
        decimation()
    with ctx.workprec(128):
        matching()
