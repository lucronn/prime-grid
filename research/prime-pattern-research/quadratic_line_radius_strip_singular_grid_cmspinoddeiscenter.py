"""Reduced-center endpoint, late-screen price and support-capacity certificates."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

from flint import fmpz
from quadratic_line_radius_strip_singular_grid_cmspinoddeisread import Field, moments, recover
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import (
    B, D_BITS, HEIGHT, K, LIMIT, M, RATES, U, W,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice import half_trace


def geometry():
    scale = 1 << 26
    center = F(19, 16)
    edge = isqrt(2*(19*(scale//16))**2)
    gap = 2*(center-F(1, 1 << 74))**2-(F(edge, scale)+F(1, 1 << 60))**2
    assert F(1, 1 << 26) < gap < F(1, 1 << 25)
    assert (F(edge+1, scale)-F(1, 1 << 60))**2 > 2*center**2
    assert edge == 112701190 and edge < 1 << 27
    assert D_BITS+M+6 < K-60 and D_BITS > 2*W+7 and 3*(D_BITS-1) > HEIGHT
    assert max(D_BITS//2-U, 2*W+7-D_BITS, U+1-D_BITS)+2 < -512
    assert (K-26) % 2 == 0 and (1 << 26)-1 <= edge
    size = 2*edge-(edge+1)//3-(edge-1)//3
    assert size == 150268254 and 1 << 27 < size < 1 << 28
    assert 2*center**2 < 4 and HEIGHT == 2*K+3
    lo = (HEIGHT-29)*301029995663//10**12+1
    hi = (HEIGHT-1)*301029995665//10**12+1
    print("Edge, selected, endpoint gap, digits", edge, size, float(gap), lo, hi)

    field = Field(28)
    # Both tails of the new interval contain indices outside the old tag test.
    for cap in (9, 10):
        positions = [i for i in range(-edge, -edge+12) if i % 3 != 2][:5]
        positions += [i for i in range(edge-12, edge+1) if i % 3 != 2][-(cap-5):]
        assert len(set(positions)) == cap and all(94906265 < abs(i) <= edge for i in positions)
        assert recover(field, moments(field, positions, cap)) == positions
    return size


def toy(widths):
    stats = Counter()
    primorial = 3*5*7*19
    for w, lag, u, v in product(widths, (2, 3), (0, 1, 3), (0, 1)):
        d = 2*w+10
        k = d+w
        scale = 1 << d
        center = (19 << (k-d//2-4))-primorial//19-primorial*u
        y = center << (d//2)
        assert gcd(y, primorial) == 1
        for p in (3, 5, 7, 19):
            expected = -(primorial//19 << (d//2)) if p == 19 else 19 << (k-4)
            assert (y-expected) % p == 0
        origin = 1+((27+90*v) << (d-1))
        stride = 1 << (k-lag-1)
        radius = isqrt(2*y*y)
        for i in range(-((radius+origin)//stride), (radius-origin)//stride+1):
            x = origin+stride*i
            label = 2*y*y-x*x
            assert label > 0 and (label+1) % scale == 0
            odd = (label+1)//scale
            assert odd % 2 and (x-1-stride*i) % 3 == 0
            stats["positions"] += 1
            if not x % 3:
                stats["excluded"] += 1
                continue
            assert fmpz(3).jacobi(label) == -1
            if min(odd % scale, -odd % scale) <= (odd-1)//(scale-1):
                stats["distance"] += 1
                continue
            prime = bool(fmpz(label).is_prime())
            first = half_trace(label, odd, d, False)
            second = half_trace(label, odd, d, True)
            assert (first+second) % label == 0 and (first == 0) == prime
            stats["trace pairs"] += 1
            assert label % 19
            stats["struck at seven"] += label % 7 == 0
            stats["primes"] += prime
    print("Widths and comparisons", widths, dict(stats))


def price(size):
    first = F(95*36999*size, 100*10000*HEIGHT)/F(693147181, 10**9)
    density = F(37003, 10000*99999999)/F(2302585092, 10**9)
    second = F(105, 100)*density**2*(size**2+3*size/F(665848, 10**7)**2)*(1+F(3, 10**12))
    tail = F(4, (LIMIT-1)**2)+F(1, 2*(LIMIT-1))+F(4, B)
    late = (1+F(1, 1 << 256))*F(1154, 1000)*tail/(1-tail)/F(159817727206008, 10**7)
    late += F(3, 1 << 64)+F(28, 1 << 96)+F(1, 1 << 120)
    false = size*RATES[False]
    root = F(141421356238, 10**11)
    assert root**2 > 2
    hits = size*(F(3, 4)*root*(1+F(1, B))+F(1, 1 << 1900))
    loss = hits/(1 << 36)+size*late+F(2, 1000)+F(1, 1 << 256)
    print("First, second, false, late", *map(float, (first, second, false, size*late)))
    print("Hits, cap loss and total debit", float(hits), float(hits/(1 << 36)), float(loss))
    for cap in (9, 10):
        penalty = max(F(z*(7-z), 12*(cap+1-z)) for z in range(1, 7))
        floor = (6*first-second)/12-penalty*false-loss
        assert floor > F(1, 2)
        print("Capacity, penalty, lower floor", cap, penalty, float(floor))
    prefix, suffix = HEIGHT-D_BITS-1, D_BITS-2
    for rate in (F(1, 1000), F(0)):
        seconds = (4*prefix+2*suffix)*F(66899224, 10**10)+(8*prefix+2*suffix+16)*rate
        proof = seconds*HEIGHT/332192847/86400
        days = 365-75-F(2, 24)-proof
        print("Proof, days, seconds/slot, seconds/bit at 9 and 10",
              *map(float, (proof, days, days*86400/size, days*86400/252, days*86400/280)))


def ceiling(cap):
    # A more favorable first moment, second moment and false budget for the reader.
    alpha = F(95*36999, 100*10000*HEIGHT)/F(693147180, 10**9)
    beta = F(105, 100)*(F(37003, 10000*99999999)/F(2302585094, 10**9))**2
    kappa, rho = beta/alpha**2, F(5, 10**9)/alpha
    assert kappa > 1 and kappa*alpha < F(1, 10) and cap*alpha < F(1, 10**6)
    peaks = []
    for r in range(1, cap+1):
        # The two pieces are linear*mu - quadratic*mu².
        def add_peak(linear, quadratic):
            point = max((r-1)/kappa, min(r/kappa, linear/(2*quadratic)))
            peaks.append((linear*point-quadratic*point**2, r, point))

        linear = F(2, r+1)
        quadratic = kappa/(r*(r+1))
        if r < cap:
            add_peak(linear-rho/(cap-r), quadratic)
        add_peak(linear+(F(r-1, r+1)-rho)/(cap+1-r),
                 quadratic+kappa/((r+1)*(cap+1-r)))
    upper, r, point = max(peaks)
    assert upper < F(1, 2)
    print("Capacity, ceiling, index and mean", cap, float(upper), r, float(point))


if __name__ == "__main__":
    population = geometry()
    toy((7, 8))
    toy((9, 10))
    price(population)
    ceiling(7)
    ceiling(8)
