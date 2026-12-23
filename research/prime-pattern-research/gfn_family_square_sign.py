"""Fixed-sign survival after the square-grid sieve. See gfn_family_square_sign.md."""

from collections import Counter
from fractions import Fraction
from math import isqrt

from flint import arb, ctx

from gfn_aligned_supply import HIGH, LOW, N


FIRST = 442_688_211_600 << 44
LIMITS = {FIRST: (108, 78), 2*FIRST: (77, 55)}  # log error in ppm


def field_checks():
    """Enumerate both successive field equations instead of inferring splitting."""
    checks = compatible = struck = 0
    for r in range(7, 1025, 2):
        if any(r % j == 0 for j in range(3, isqrt(r)+1, 2)):
            continue
        squares = Counter(x*x % r for x in range(r))
        for n in (4, 8, 16, 32):
            # The second tuple entry is U's integral coefficient. The third
            # specifies whether U also contains sqrt(2).
            for degree, a, twist in ((n, 10, False), (2*n, 10, False),
                                     (2*n, 10, True), (2*n, 5, True)):
                base = a if degree == n else a*a*(2 if twist else 1)
                roots = [z for z in range(r) if pow(z, degree, r) == r-1]
                expected = degree if (r-1) % (2*degree) == 0 else 0
                assert len(roots) == expected
                if twist:
                    assert sum(pow(2*x*x, n, r) == r-1 for x in range(r)) == expected
                count = 0
                for z in roots:
                    u = a
                    if twist:
                        w = pow(z, degree//4, r)
                        root_two = (w + pow(w, -1, r)) % r
                        assert root_two**2 % r == 2
                        u *= root_two
                    count += squares[u*z % r]
                t, rem = divmod(r-1, 2*degree)
                accept = rem == 0 and pow(base, n*t, r) == (-1)**t % r
                assert count == 2*degree*accept
                hit = pow(base, n, r) == r-1
                assert not hit or accept
                checks += 1
                compatible += accept
                struck += hit
    assert (checks, compatible, struck) == (2704, 88, 14)
    print("Small field cases, compatible, actual strikes", checks, compatible, struck)


def interval_bound(x, degree):
    """Prime-ideal partial summation using directed intervals, all natural logs."""
    d = 2*degree
    u = arb(x).log()
    log_base = arb(159)*arb(2).log()
    disc = 2*degree*arb(degree).log() + degree*arb(4).log() + N*log_base
    c = (1/(2*arb.pi()) + 2/u)*disc + d
    e = d*(1/(8*arb.pi()) + 2/u**2)
    lower = (c + e*u + 2*(1+1/u)*(c+e*(u+2)))/arb(x).sqrt()
    upper = (c + e*256*arb(2).log())/(1 << 128)
    nonlinear = arb(d)/x + arb(d)**2/(2*(x-1-d))
    return lower + upper + nonlinear


def rational_check(x, degree):
    """Use a different majorant, bounding the constant term divided by log t."""
    d = 2*degree
    k = x.bit_length()-1
    assert (1 << (16*k+11)) < x**16 < (1 << (16*k+12))
    lo, hi = Fraction(6931, 10000), Fraction(6932, 10000)
    pi = Fraction(31415, 10000)
    u = (k+Fraction(11, 16))*lo
    v = (k+Fraction(3, 4))*hi
    disc = degree*(2*(degree.bit_length()-1)+2+Fraction(159*N, degree))*hi
    constant = 2*(disc+d)/u + disc/(2*pi) + d
    slope = d/(8*pi)
    start = (constant+slope*v+2*(1+1/u)*(constant+slope*(v+2)))/isqrt(x)
    end = (constant+slope*256*hi)/(1 << 128)
    return start + end + Fraction(d, x) + Fraction(d*d, 2*(x-1-d))


def audit():
    assert N == 1 << 21 and HIGH < 1 << 159
    assert 332_192_806 < N*arb(LOW).log()/arb(2).log()
    assert N*arb(HIGH+1).log()/arb(2).log() < 333_192_839
    assert arb(6931)/10000 < arb(2).log() < arb(6932)/10000
    assert arb(31415)/10000 < arb.pi()
    for x, limits in LIMITS.items():
        for degree, ceiling in zip((2*N, N), limits, strict=True):
            directed = interval_bound(x, degree)*10**6
            rational = rational_check(x, degree)*10**6
            assert directed < ceiling and rational < ceiling
            print("Cutoff, D, directed ppm, rational ppm, ceiling", x, degree,
                  directed.str(13), round(float(rational), 8), ceiling)
    assert arb(333_192_839)/332_192_806 * (arb(216)/10**6).exp() < arb(100323)/100000


def historical_capacity():
    """Count possible square-family bases in the two public windows, before sieving."""
    total = arb(0)
    for n, low, high in ((16, 1 << 28, 9 << 26), (17, 1 << 26, 1 << 28)):
        counts = []
        for k in (1, 2):
            roots = range(isqrt((low-1)//k)+1, isqrt((high-1)//k)+1)
            counts.append(sum(1 for a in roots if a % 3 and k*a*a % 2 == 0))
        total += arb("1.781072417990198")*27*sum(counts)/((1 << n)*(low.bit_length()-1))
        print("Historical n, possible squares and twice squares", n, *counts)
    assert total < arb("0.266")
    print("27-bit model upper expectation before exclusions", total.str(12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    field_checks()
    with ctx.workprec(192):
        audit()
        historical_capacity()
