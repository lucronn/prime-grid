"""CRT centers with a single copy of each small split prime."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt

from flint import fmpz

from structure import primes_through
from theta_decode import locator, split_roots
from quadratic_line_radius_strip_singular_grid_cmspinoddeislist import SHIFT, TagField, decode, sketch
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislow import exp_upper
from quadratic_line_radius_strip_singular_grid_cmspinoddeisrect import cutoff
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import (
    B, D_BITS, HEIGHT, K, LIMIT, M, R, U, W,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice import half_trace


def geometry():
    center = F(11, 8)
    scale = 1 << 24
    edge = isqrt(2*(11*(scale//8))**2)
    gap = 2*(center-F(1, 1 << 75))**2-(F(edge, scale)+F(1, 1 << 60))**2
    assert F(1, 1 << 23) < gap < F(1, 1 << 22)
    assert (F(edge+1, scale)-F(1, 1 << 60))**2 > 2*center**2
    assert 2*center**2 < 4 and edge == 32624028 and edge < 1 << 25
    assert K-24 > D_BITS+M+6 and D_BITS+M+6 < K-60
    assert max(D_BITS//2-U, 2*W+7-D_BITS, U+1-D_BITS)+2 < -512
    assert 3*(D_BITS-1) > HEIGHT and (K-24) % 2 == 0
    size = 2*edge-(edge+1)//3-(edge-1)//3
    assert size == 43498705 and 1 << 25 < size < 1 << 26
    lo = (HEIGHT-26)*301029995663//10**12+1
    hi = (HEIGHT-1)*301029995665//10**12+1
    print("Radius, selected count, normalized gap and digits", edge, size, float(gap), lo, hi)
    return size


def products():
    # Round each multiplication outwards. No actual primorial is required.
    scale = 10**20
    lower = upper = mean = scale
    bits = count = reciprocal = active = 0
    for p in primes_through(B):
        if p == 2:
            continue
        bits += p.bit_length()
        if p % 8 not in (1, 7):
            continue
        reciprocal += scale//(p*(p-2))+1
        active += 2*scale//p+1
        if p > LIMIT:
            continue
        bits += p.bit_length()
        count += 1
        lower += lower//(p-2)
        upper += (upper+p-3)//(p-2)
        mean += (mean+p-1)//p
    assert count == 3263 and bits == 1596026 and bits < 2*B
    assert F(reciprocal, scale) < F(42015, 10**6) and F(active, scale) < F(277, 100)
    assert 6+16+30+2*(count+(R+1)//20)-M < -43_000_000
    assert F(235570087075, 10**11) < F(lower, scale) <= F(upper, scale) < F(235570087076, 10**11)
    assert F(mean, scale) < F(220161039892, 10**11)
    print("Primes, CRT bits, lower and upper factors, count factor", count, bits,
          lower, upper, mean, "over", scale)
    return F(lower, scale), F(upper, scale), F(mean, scale)


def price(size, gain_lo, gain_hi, mean_hi):
    first = F(95*36999*size, 100*10000*HEIGHT)*gain_lo/F(693147181, 10**9)
    density = F(37003, 10000*99999999)*gain_hi/F(2302585092, 10**9)
    second = F(105, 100)*density**2*(size**2+3*size/F(665848, 10**7)**2)*(1+F(3, 10**12))
    tail = F(4, (LIMIT-1)**2)+F(1, 2*(LIMIT-1))+F(4, B)
    small = gain_hi*(1+F(1, 1 << 256))*F(1154, 1000)*tail/(1-tail)/F(159817727206008, 10**7)
    false = size*(small+F(3, 1 << 64)+F(28, 1 << 96)+F(1, 1 << 120))+F(1, 1 << 220)
    root = F(141421356238, 10**11)
    assert root**2 > 2
    hits = size*(F(3, 4)*root*mean_hi*(1+F(1, B))+F(1, 1 << 1900))
    loss = hits/(1 << 36)+false+F(2, 1000)+F(1, 1 << 256)
    print("First, second, false, hits and losses", *map(float, (first, second, false, hits, loss)))

    # First three positions of an ordered four-XOR, dropping the last frozen test.
    t = F(42015, 10**6)
    active = F(277, 100)
    inv = exp_upper(active+2*t)
    triples = size*gain_hi
    for r in (1, 2):
        triples *= size*gain_hi*exp_upper(4*r*t)+2*inv*exp_upper((2*r-1)*active)
    gamma = F(6232, 10000)*F(6931, 10000)/2
    base = (1+F(1, 1 << 256))*(F(1154, 1000)/(gamma*(72000000-80)))**4/(1-F(1, B))**48
    collision = base*inv*triples+F(1, 1 << 200)
    for z in range(17):
        assert F(z*(4-z), 4) <= int(1 <= z <= 3)
        assert F(z*(5-z), 6) <= int(1 <= z <= 4)
        assert F(14*z-3*z*z, 16) <= int(1 <= z <= 3)+F(z == 4, 2)
    three = (3*first-second)/4-loss
    four = (4*first-second)/6-loss
    quadratic = (11*first-3*second)/16-loss-collision/2
    both = four-collision
    assert three < F(1, 2) < quadratic < both < four
    print("Four-XOR and floors for three, four, list, both",
          *map(float, (collision, three, four, quadratic, both)))
    for rate in (F(1, 1000), F(0)):
        prefix, suffix = HEIGHT-D_BITS-1, D_BITS-2
        seconds = (4*prefix+2*suffix)*F(66899224, 10**10)+(8*prefix+2*suffix+16)*rate
        proof = seconds*HEIGHT/332192847/86400
        days = 365-75-F(2, 24)-proof
        print("Proof, evaluator days, seconds per slot and per quadratic bit, days for two attempts",
              *map(float, (proof, days, 86400*days/size, 86400*days/105, days-proof)))
    return false


def state_ceiling(false):
    # The older product uses two forbidden roots. Change the frozen prefix to one.
    head, prices, bad, scale = cutoff(40_000_000, M//2)
    assert F(bad, scale)+F(1, 1 << 100) < F(116, 1000)
    nats = (F(2, 5)*111+F(15, 4)*26)*F(693148, 10**6)+F(116, 1000)
    assert nats < 100 and head[99] == 1289 and 16*head[99] < LIMIT
    upper = prices[100]
    for p in primes_through(LIMIT):
        if p > head[99] and p % 8 in (1, 7):
            upper += (upper*(p-2)+p*p-1)//(p*p)
    ceiling = F(upper, scale)+false
    assert ceiling < F(513, 1000)
    print("Forward 105, nats, one-root upper with false debit", float(nats), float(ceiling))


def local():
    stats = Counter()
    for p in (7, 17, 23):
        counts = Counter()
        for a, b, c, d in product(range(p), repeat=4):
            q = a*a+b*b+3*(c*c+d*d)
            counts[q % p] += 1
        assert counts[0]-1 == (p-1)*(p+1)**2
        assert counts[1] == p**3-p and (counts[0]-1)*p == counts[1]*(p+1)
        assert all((p*p*j*j-p) % (p*p) for j in range(p))
        stats["tuples"] += p**4
        for y in (1, p):
            for slots in ((0,), (0, 1), (0, 2, p), (0, 1, 2, 3)):
                roots = {x for x in range(p) if (2*y*y-x*x) % p == 0}
                assert len(roots) == (1 if p == y else 2)
                for j in range(p):
                    previous = {r-i for r in roots for i in slots}
                    blocked = {s % p for s in previous}
                    overlap = sum((j-i-r+s) % p == 0 for i in slots for r in roots for s in roots)
                    allowed = [x for x in range(p) if x not in blocked]
                    hits = sum((x+j) % p not in roots for x in allowed)
                    assert p*hits <= len(allowed)*(p-len(roots)+overlap)
                    stats["slot laws"] += 1
    print("Local controls", dict(stats))


def centers(lo, hi):
    stats = Counter()
    groups = factor(hi//2-1)
    for y in range(lo, hi+1, 2):
        if not y % 3 or y % 7:
            continue
        counts, _, _ = coefficients(groups, y)
        radius = isqrt(2*y*y)
        for x in range(1-4*((radius+1)//4), radius+1, 4):
            if x % 3 == 0:
                continue
            n = 2*y*y-x*x
            value = counts[(x-1)//4]
            prime = all(n % p for p in range(2, isqrt(n)+1))
            stats["selected"] += 1
            stats["primes"] += prime
            assert not prime or value == 1
            if x % 7 or not value % 2:
                continue
            special = 7*isqrt(n//7)**2 == n
            if y % 49:
                assert special
                stats["common marked"] += 1
            elif y % 343:
                stats["valuation two counterexamples"] += not special
    print("Centers", lo, hi, dict(stats))
    return stats


def integration(lo, hi):
    field = TagField()
    groups = factor(hi//2-1)
    tested = Counter()
    stats = Counter()
    for y in range(lo, hi+1, 2):
        if y % 7 or not y % 49 or not y % 3:
            continue
        counts, _, _ = coefficients(groups, y)
        for stride in (2, 4, 8, 16, 32, 64, 128):
            for residue in range(stride):
                word = [(j-residue)//stride for j, value in counts.items()
                        if j % stride == residue for _ in range(value)]
                true = tuple(sorted(i for i, count in Counter(word).items() if count % 2))
                m = len(true)
                if m > 4 or tested[m] >= 2:
                    continue
                tested[m] += 1
                stats["terms"] += len(word)
                stats["cancelled"] += len(word)-m
                answer = sketch(field, word)
                _, (first, third, fifth, _) = answer
                seventh = 0
                for i in word:
                    seventh ^= field.power(i+SHIFT, 7)
                roots = split_roots(field, locator(field, [first, third, fifth, seventh]))
                assert tuple(sorted(tag-SHIFT for tag in roots)) == true
                if m == 4 and first == 0:
                    stats["exception"] += 1
                else:
                    assert true in decode(field, answer)
                    stats["lists"] += 1
        if sum(tested.values()) == 10:
            break
    assert sum(tested.values()) == 10
    print("Integrated sections", lo, hi, dict(tested), dict(stats))


def trace_check(widths):
    stats = Counter()
    modulus = 3*5*7**2*17**2
    residue = next(t for t in range(modulus) if t % 15 == 1 and t % 49 == 7 and t % 289 == 17)
    for w, u, v in product(widths, (0, 1), (0, 1)):
        d = 2*w+10
        k = d+w
        top = 11 << (k-d//2-3)
        y = (top-(top-residue) % modulus-modulus*u) << (d//2)
        assert y > 0 and y % 49 and y % 289 and y % 119 == 0
        x0 = 1+((27+90*v) << (d-1))
        stride = 1 << (k-4)
        radius = isqrt(2*y*y)
        for i in range(-((radius+x0)//stride), (radius-x0)//stride+1):
            x = x0+stride*i
            if not x % 3:
                continue
            n = 2*y*y-x*x
            scale = 1 << d
            odd, rem = divmod(n+1, scale)
            assert not rem and odd % 2 and n % 24 == 7
            if min(odd % scale, -odd % scale) <= (odd-1)//(scale-1):
                stats["distance"] += 1
                continue
            prime = bool(fmpz(n).is_prime())
            a = half_trace(n, odd, d, False)
            b = half_trace(n, odd, d, True)
            assert (a+b) % n == 0 and (a == 0) == prime
            stats["compared"] += 1
            stats["primes"] += prime
    print("Widths and paired proofs", widths, dict(stats))


if __name__ == "__main__":
    state_ceiling(price(geometry(), *products()))
    local()
    small = centers(2, 256)
    large = centers(258, 1024)
    assert (small+large)["common marked"] and (small+large)["valuation two counterexamples"]
    integration(2, 256)
    integration(258, 1024)
    trace_check((9, 10))
    trace_check((11, 12))
