"""Rectangular uniqueness, common starts and physical bounds for the narrow split."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from math import gcd, isqrt

from gfn_theta_line_lift import locate
from gfn_theta_line_lift_price import BITS, DAY, HALF, K, LOG_H, PANEL, TARIFF, YEAR, Y


def physical():
    shift = 117_000_000
    # Overcharge both sides for all powers of small primes and an extra copy.
    small = 1026*26+20*7
    upper_j0 = shift+96_987_712-48_402_918+small
    upper_t0 = shift+48_402_919+small
    assert 4*K < Y and isqrt(4*K) < 8192
    assert BITS < 4*shift and 2*shift-2-26 > HALF+1+55
    for h in (HALF, HALF-1):
        assert upper_j0 < h-48
        starts = LOG_H-26-(h+1)-upper_t0-3-1
        ratio = 1 << (LOG_H-2*h)
        assert starts > 660_000 and ratio*K < Y
        print("J exponent, J0 upper, T0 upper, start bits, outer fraction",
              h, upper_j0, upper_t0, starts, ratio*K/Y)
    baseline = 2*BITS-112_000_000
    for s in (170_000_000, 200_000_000, 2*shift):
        steps = 2*BITS-s
        one = steps*2*TARIFF
        remaining = YEAR-75*DAY-2*one
        print("Shift, ops, modeled reduction %, proof, remaining, per visit", s, steps,
              round(100*(1-D(steps)/baseline), 6), one, remaining, round(remaining/(PANEL-1), 8))
        print("Direct", [round((75*DAY+(n+1)*one)/YEAR, 3) for n in (5054419, 5105474)])


def panel(scale, starts, high, stats):
    # The only residual primes after stripping 2,3,5 can be 7 and 11.
    C = 5 << 15
    J = scale*C
    assert high <= 11 and isqrt(high) == 3
    assert (-7) % 5 == (3*11) % 5 == 3
    assert 2**27 > J*(3*(high+1)+high*4)+2*high
    assert max(starts)*4 <= high*scale
    F = J*C
    small_products = {w*k: (w, k) for w in starts for k in (1, 4)}
    assert len(small_products) == len(starts)*2
    limit = max(small_products)
    actual = defaultdict(list)
    for r, (w, k) in small_products.items():
        n = 1+F*r
        assert n % 3 == 2
        for a in range(3, isqrt(n)+1, 2):
            if n % a == 0:
                b = n//a
                actual[a % J].append((w, k, a, b))
                stats["pairs"] += 1
                stats["central"] += a >= J
                stats["unitary"] += gcd(a, b) == 1
    selected = set(actual) | set(range(1, J, 181))
    for d in selected:
        if gcd(d, J) > 1:
            continue
        inv = pow(d, -1, F)
        hits = []
        for x in range(4):
            b = pow(d+J*x, -1, F)
            if b//J <= high:
                hits.append((x, b//J))
        assert len(hits) <= 1
        recovered = []
        xy = locate(d, inv, J, C, high)
        assert [p for p in hits if min(p)] == ([] if xy is None else [xy])
        if xy:
            x, y = xy
            a, b = d+J*x, inv % J+J*y
            r, rem = divmod(a*b-1, F)
            assert not rem
            if a < b and r in small_products:
                recovered.append((*small_products[r], a, b))
        if d > limit:
            r, rem = divmod(d*inv-1, F)
            assert not rem
            if d < inv and r in small_products:
                recovered.append((*small_products[r], d, inv))
        elif d > 1:
            for w in starts:
                if gcd(d, w) != 1:
                    continue
                b = pow(d, -1, F*w)
                k = (d*b-1)//(F*w)
                if d < b and k in (1, 4):
                    recovered.append((w, k, d, b))
        assert sorted(recovered) == sorted(actual[d])
        stats["groups"] += 1
        stats["hits"] += len(hits)
        stats["multiple below cut"] += len(actual[d]) > 1 and d <= limit


if __name__ == "__main__":
    physical()
    totals = Counter()
    panel(2, (5,), 10, totals)
    panel(5, (5, 11), 9, totals)
    panel(7, (7, 13, 19), 11, totals)
    print("Control panels", totals)
