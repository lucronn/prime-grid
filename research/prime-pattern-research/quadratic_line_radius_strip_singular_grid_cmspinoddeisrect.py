"""A rectangle and an asymmetric entropy bound for exact or noisy address evaluation."""

from fractions import Fraction as F
from itertools import compress, product
from math import comb, factorial, isqrt, log

from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import B, LIMIT, M


def cutoff(top, width):
    cap = (width-129)*1024
    # log2(k+1) rounded up in 1/1024 steps for the leading seven bits.
    bits = [0]*128
    for k in range(64, 128):
        bits[k] = ((k+1)**1024-1).bit_length()
    sieve = bytearray([1])*((top+1)//2)
    sieve[0] = 0
    for p in range(3, isqrt(top)+1, 2):
        if sieve[p//2]:
            start = p*p//2
            sieve[start::p] = bytes((len(sieve)-1-start)//p+1)
    scale = 1 << 56
    size = count = bad = 0
    head = []
    survival = scale
    last = 0
    for p in compress(range(1, top+1, 2), sieve):
        if p % 8 not in (1, 7):
            continue
        cut = p.bit_length()-7
        cost = (cut*1024+bits[p >> cut]) if cut >= 0 else 1024*(cut+7)
        cost *= 2 if p <= 65536 else 1
        if size+cost > cap:
            break
        size += cost
        count += 1
        last = p
        if p > 1 << 20:
            bad += scale//p+1
        if len(head) < 800:
            head.append(p)
        else:
            survival -= (2*survival)//(p+2)
    assert len(head) == 800
    prices = [survival]
    for p in reversed(head):
        survival -= (2*survival)//(p+2)
        prices.append(survival)
    print(last, count, size/1024, bad/scale)
    return head, prices[::-1], bad, scale


def analytic_checks():
    # Interval arithmetic for exp and log at the test points of the convex bound.
    def exponential(x):
        low = sum(x**n/factorial(n) for n in range(30))
        return low, low+x**30/factorial(30)/(1-x/31)

    def logarithm(v):
        t = (1-v)/(1+v)
        partial = -2*sum(t**n/n for n in range(1, 121, 2))
        return partial-2*t**121/(121*(1-t*t)), partial

    a, b = F(2, 5), F(15, 4)
    v = F(1, 10)
    exp_lo, exp_hi = exponential((1-v)/a)
    log_lo, log_hi = logarithm(v)
    lower = b*(v*log_lo-v+1)-a*(exp_hi-1-(1-v)/a)
    slope_lo = b*log_lo+exp_lo-1
    slope_hi = b*log_hi+exp_hi-1
    assert lower > F(16, 1000) and F(-15, 100) < slope_lo < slope_hi < 0
    end = F(1, 5)
    exp_lo, exp_hi = exponential((1-end)/a)
    assert b*logarithm(end)[0]+exp_lo-1 > 0
    assert end*exp_hi < a*b and exponential((1-a)/a)[0] > b
    for i in range(51):
        for j in range(51):
            u, v = i/10, j/10
            d1 = u*log(u)-u+1 if u else 1
            d2 = v*log(v)-v+1 if v else 1
            assert .4*d1+3.75*d2+(u-1)*(v-1) >= -1.e-13
    print("Tangent lower, slope lower and scalar checks", float(lower), float(slope_lo), 51**2)


def rectangles():
    count = 0
    for p in (5, 7, 11, 17):
        for r, s in ((1, 2), (2, 2), (3, 2), (4, 3)):
            actual = 0
            for rows in product(range(p), repeat=r):
                forbidden = set(rows) | {(x+1) % p for x in rows}
                actual += (p-len(forbidden))**s
            formula = 0
            for d in range(1, r+1):
                onto = sum((-1)**i*comb(d, i)*(d-i)**r for i in range(d+1))
                for k in range(1, min(d, p-d)+1):
                    subsets = p*comb(d-1, k-1)*comb(p-d-1, k-1)//k
                    formula += onto*subsets*(p-d-k)**s
            assert actual == formula
            count += 1
    print("Rectangle formulas", count)


def exception():
    # At least one large cofactor prime, and an arbitrary frozen prefix.
    t = F(4, (LIMIT-1)**2)+F(1, 2*(LIMIT-1))+F(4, B)
    extra = F(10701, 10000)*t/(1-t)
    tail = F(3, 1 << 64)+F(28, 1 << 96)+F(1, 1 << 120)
    value = (1+F(1, 1 << 256))*F(1154, 1000)*extra/F(159817727206008, 10**7)
    return 126541687*(value+tail)


def prices():
    head, survival, bad, scale = cutoff(40_000_000, M//2)
    assert F(bad, scale)+F(1, 1 << 100) < F(116, 1000)
    loss = exception()
    assert loss < F(113, 10**6)
    print("Selection exception", float(loss))
    last = max(k for k, val in enumerate(survival) if F(val, scale)+loss < F(1, 2))
    print("Last passing integral budget", last, head[last-1])
    for forward, back in ((280, 0), (900, 8), (1000, 9)):
        cost = F(2, 5)*(forward+6)+F(15, 4)*(back+27)
        bound = cost*F(693148, 10**6)+F(116, 1000)
        spent = -(-bound.numerator//bound.denominator)
        value = F(survival[spent], scale)+loss
        assert value < F(1, 2)
        print("Forward, backward, nats, rounded, upper", forward, back,
              float(bound), spent, float(value))


if __name__ == "__main__":
    analytic_checks()
    rectangles()
    prices()
