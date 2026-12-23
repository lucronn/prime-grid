"""Check finite-screen error, prime interval constants and individual line pricing."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, isqrt, prod

from gfn_theta_line_circle_discriminants import character, primes_through


Y = 2**25
OUTER = 32_769
ORDER = 160


def constants():
    log2 = D(2).ln()
    a, b, s = (k*log2 for k in (25, 26, 43))
    tiny = D("1e-30")

    def small(t):
        return D("24.864")/((t/2).exp()*t)

    def tail(t):
        return D(".002336")*(1/t+D("1.5")/t**2)

    assert 2**43 < 10**13 and 2**43 > 2_261_078_657
    assert D("1.006")*2**39 < 10**12 and 2**39 > 7_932_309_757
    assert -D(".9999866037").ln() < D(".000013397")
    first = D(".000013397")+small(a)+1/D(Y-1)
    middle = small(b)+tail(s)+1/D(2*Y-1)
    middle_scaled = max(t*(small(t)+tail(s)) for t in (b, s))+b/(2*Y-1)
    last = s*tail(s)+s/(2**43-1)
    scaled = max(b*first, middle_scaled, last)+2*a/(Y-1)
    assert max(first, middle, tail(s)+1/D(2**43-1))+2/D(Y-1)+tiny < D(".000262")
    assert scaled+tiny < D(".00471")
    print("Ordinary log error, scaled error including content",
          round(max(first, middle), 12), round(scaled, 12))

    harmonic = 2*((D(OUTER)/25).ln()+small(a)+tail(s))
    assert harmonic < 15
    assert 15**ORDER*2**300 < factorial(ORDER)
    assert OUTER*ORDER+512+160_403_000 < 166_096_404
    assert OUTER*ORDER+512+166_096_418+6 < 171_789_859-350_000
    assert D(15).exp() < 2**22 and D(-16).exp() > D(2)**-24
    assert D(15)/(1-D(2)/Y) < 16
    assert 16_386-OUTER < -16_000
    print("Forbidden mass and largest base-2 intersection exponent", round(harmonic, 10), OUTER*ORDER+512)

    for alpha, classes, start, large_error, lower in (
            (D("1.006"), 1, 39, D(".000803"), D(".00524")),
            (D("1.013"), 2, 42, D(".001168"), D(".00499"))):
        small_loss = classes*D("2.072")*(1+alpha.sqrt())/D(Y).sqrt()
        large_loss = large_error*(1+alpha)/(start*log2)
        assert alpha*2**start < (10**12 if classes == 1 else 10**13)
        theta = (alpha-1)/classes-max(small_loss, large_loss)
        multiplier = theta/((alpha+1/D(Y))*(1+alpha.ln()/a))
        assert multiplier > lower
        assert (lower-D(".00471"))/(16_384*log2) > D(2)**-26
        print("Extension, weighted log advantage lower", alpha, round(multiplier, 10))

    assert D("2.072")/D(Y).sqrt() < D(".0004")
    assert D(".000803")/(39*log2) < D(".0004")
    price_limit = D(".000262")+2/D(Y-1)+tiny
    assert price_limit.exp() < D("1.000263")
    jump = D("2.1")
    assert D(".9996")*jump/(1+jump.ln()/a) > D("2.0008")
    assert D(".9996")*D(".1")/(1+D("1.1").ln()/a) > D(".0024")
    slope = 1/(14*jump-1)
    intercept = (jump-1/D(14)).ln()-slope*D(14).ln()
    assert slope < D(".03522") and intercept < D(".61441")
    assert intercept/a < D(".0355")
    extra = D(".0004")*(D(".0355")+2/a)+1/D(Y-1)
    upper = D("1.0355")*(price_limit+extra).exp()
    assert upper < D("1.03584")
    print("Line and prime count upper factors", round(price_limit.exp(), 10), round(upper, 10))


def line_prices():
    # Price the chosen lines and every direct prefix as exact survival factors.
    cases = defeated = local = 0
    for cutoff in (7, 13, 31, 59):
        primes = [p for p in primes_through(250) if p > cutoff]
        split = [p for p in primes if character(p) == 1][:6]
        lines = [p for p in split for _ in range(2)]
        for p in split:
            root = next(k for k in range(p) if k*k % p == 2)
            counts = [0, 0]
            for x, y in product(range(p), repeat=2):
                first = (x-root*y) % p != 0
                second = (x+root*y) % p != 0
                counts[0] += first
                counts[1] += first and second
            assert counts == [p*(p-1), (p-1)**2] and counts[0] > counts[1]
            local += 1
        direct = signed = peak = F(1)
        for m in range(len(lines)+1):
            if m:
                p = primes[m-1]
                survive = F(p-1, p)
                direct *= survive
                signed *= survive**(-character(p))
                peak = max(peak, signed)
            for selected in combinations(lines, m):
                remaining = prod(F(p-1, p) for p in selected)
                assert direct/remaining <= peak
                defeated += direct > remaining
                cases += 1
    assert defeated > 0
    print("Local line pairs, menus, direct losses", local, cases, defeated)


def count_lattices():
    cases = 0
    ell = sum(F(1, (2*k+1)*2**(k+1)) for k in range(60))
    # A single line above the cutoff can have a much longer period than the box.
    for first, last, step in ((41, 8201, 7), (641, 81689, 25), (321, 201601, 33)):
        area = (last-first)*ell/2
        for p, root in ((17, 6), (97, 14), (10007, 2641)):
            assert root**2 % p == 2
            for sign in (-1, 1):
                counts = {}
                for y in range(1, isqrt(last//2)+1):
                    left = max(2*y+1, isqrt(first+2*y*y-1)+1)
                    right = isqrt(last+2*y*y)
                    x0 = left+(sign*root*y-left) % p
                    for x in range(x0, right+1, p):
                        key = x % step, y % step
                        counts[key] = counts.get(key, 0)+1
                for pair in product(range(step), repeat=2):
                    error = abs(counts.get(pair, 0)*step**2-area/p)
                    assert error+F(last, 2**60) < 3*step*isqrt(last)
                    cases += 1
    print("Translated single-line estimates", cases)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        constants()
    line_prices()
    count_lattices()
