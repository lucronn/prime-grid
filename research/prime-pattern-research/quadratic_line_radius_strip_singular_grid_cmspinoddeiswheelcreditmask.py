"""Price an exact angular mask, and compare both descent rules on physical toy rows."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import factor, coefficients, signed_half
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import K, SCALE, ceiling, up
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair import HEIGHTS, LEVEL, LOSS, SLICES, bins, coefficient, estimates
from structure import primes_through


def scan():
    costs = []
    for q in sorted(set(range(176000, 440001, 4000)) | {262144}):
        for r in (HEIGHTS[0], HEIGHTS[2]):
            first, _, false, _ = estimates(q, r, LEVEL)
            counts = [c for c, _ in bins(q, r)]
            cross = sum(c*(c-1) for c in counts)
            pair = ceiling(coefficient(LEVEL)*F(65537, 65536)**2*cross/SLICES+F(1, 2**256))
            gain = first-pair
            if gain <= 0:
                continue

            def probability(n):
                return SCALE-power_bound(SCALE-gain, n, SCALE, True)-n*false-LOSS

            lo, hi = 0, 2048
            if probability(hi) < SCALE//2:
                continue
            while hi-lo > 1:
                mid = (hi+lo)//2
                if probability(mid) >= SCALE//2:
                    hi = mid
                else:
                    lo = mid
            assert probability(lo) < SCALE//2 <= probability(hi)
            assert gain*power_bound(SCALE-gain, lo, SCALE, False) > false*SCALE
            binary = ((8*q*q).bit_length()+1)//2
            rank = (max(counts)-1).bit_length()
            costs.append((q, r, hi, binary, rank, probability(hi), probability(lo),
                          first, pair, false, cross, max(counts)))
    print("Feasible shapes", len(costs))
    for field in (3, 4):
        best = min(costs, key=lambda row: (row[2]+row[field], -row[5]))
        q, r, n, binary, rank = best[:5]
        calls = n+best[field]
        mean = 72323*F(q, 65536)*(1+r)/(1+HEIGHTS[0])
        print("Best", field, calls, q, str(r), n, binary, rank, best[-2:],
              *(float(v/SCALE) for v in best[5:10]))
        print("Mean, 34-bit, seconds", float(mean), float(n*mean/(2**34-1)),
              15612801/calls, 17612443/calls)
        print("Inputs", n*3352, n*(2*K-111490646-(q-1).bit_length()-1+128))
    for row in costs:
        if row[0] in (176000, 262144) and row[1] == HEIGHTS[2]:
            print("Control", row[0], row[2:5], float(row[5]/SCALE))


def replay_price():
    # Reconstruct the winning count with exact rational products and Decimal endpoints.
    from decimal import Decimal, localcontext

    wheel = [p for p in primes_through(65536) if p > 3 and (p <= 1024 or p % 8 in (1, 7))]
    split = [p for p in wheel if p % 8 in (1, 7)]
    inert = [p for p in wheel if p % 8 not in (1, 7)]
    ds = F(prod(p-1 for p in split), prod(split))**2
    density = ds*F(prod(p*p-1 for p in inert), prod(inert)**2)
    q, r, level = 236000, F(2809, 16384), 82820000
    ratio = F(q*prod(wheel), 1 << (47693+18))
    assert 2*ratio > 1 and len(wheel) == 3352

    def cover(precision):
        with localcontext() as ctx:
            ctx.prec = precision
            start = Decimal(2809)/16384
            step = (1-start)/4096

            def span(lo, hi):
                length = max(0, int(hi.to_integral_value(rounding="ROUND_CEILING"))-int(lo))
                return 2*((2*length+2)//3)

            counts = []
            for i in range(4096):
                lo = q*(start+i*step)
                hi = lo+q*step
                first = max(Decimal(0), 2*lo*lo-q*q).sqrt()
                second = max(lo, max(Decimal(0), 2*lo*lo-Decimal(2*q*q)/9).sqrt())
                third = max(4*lo/3, (3*lo-start*q)/2)
                counts.append(span(first, hi)+span(second, 4*hi/3)+span(third, hi*Decimal(2).sqrt()))
            return counts

    counts = cover(42)
    assert counts == cover(70)
    cross = sum(n*(n-1) for n in counts)
    assert (cross, max(counts)) == (107485066969348, 249792)
    scale = 10**30
    low = F(int(density*scale), scale)
    high = low+F(1, scale)
    ds = F(int(ds*scale), scale)
    gamma = F(6232, 10000)*F(6931, 10000)/2
    pair = 2*(F(1197660572, 10**9)*F(65537, 65536)/(ds*gamma*(level-40)))**2*F(cross, 4096)
    mass = F(11, 9)-F(1, 1 << 127)
    first = (1-F(1, 1 << 256))*3*q*mass/(2*(1-r)*high*(2*K+1)*F(693147181, 10**9))
    false = 12*q*F(354, 10**8)/((1-r)*low*(2*K-452)*F(693147180, 10**9))+F(1, 1 << 80)
    results = [1-(1-first+pair+F(1, 1 << 256))**n-F(2, 1000)-n*false for n in (112, 113)]
    assert results[0] < F(1, 2) < results[1]
    print("Repriced", float(ratio), cross, max(counts), *(float(p) for p in results))


def geometric(base, start, stop, prime):
    # Evaluate a half-open geometric mask without dividing by 1-base.
    value = 0
    power = 1
    for digit in bin(stop-start)[2:]:
        value = value*(1+power) % prime
        power = power*power % prime
        if digit == "1":
            value = (value+power) % prime
            power = power*base % prime
    return pow(base, start, prime)*value % prime


def windows(y, size, r):
    a, b = r.numerator, r.denominator
    edges = (
        (1+isqrt(max(0, 2*y*y-size*size)), y-1),
        (1+max(y, isqrt(max(0, (18*y*y-2*size*size)//9))), (4*y-1)//3),
        (1+max(4*y//3, (3*y*b-a*size)//(2*b)), isqrt(2*y*y-1)),
    )
    return [(lo, hi, k) for k, (a, b) in enumerate(edges) if a <= b
            for lo, hi in ((a, b), (-b, -a))]


def physical(wheel, q):
    r = HEIGHTS[2]
    stride = 16*wheel
    size = stride*q
    series = factor(size//2)
    primes = set(primes_through(size*size))
    expected = Counter({p: 1+int(9*p < 2*size*size) for p in primes
                        if p % 16 == 7 and p % 3 == 1 and gcd(p, wheel) == 1})
    copies, stats = Counter(), Counter()
    for y in range(2*up(r.numerator*size, 2*r.denominator), size, 2):
        if y % 3 == 0:
            continue
        line = coefficients(series, y)[0]
        edges = windows(y, size, r)
        for x0 in range(1, stride, 4):
            if (x0*x0-2*y*y-1+8) % 16 or gcd(2*y*y-x0*x0, wheel) > 1:
                continue
            signed = {}
            pieces = []
            for lo, hi, k in edges:
                start, stop = up(lo-x0, stride), (hi-x0)//stride+1
                if start < stop:
                    pieces.append((start, stop))
                for i in range(start, stop):
                    assert i not in signed
                    signed[i] = k
            assert len(pieces) <= 6
            for base in (1, 7):
                mask = sum(geometric(base, start, stop, 65537) for start, stop in pieces)
                assert mask % 65537 == sum(pow(base, i, 65537) for i in signed) % 65537
                stats["geometric checks"] += 1
            true = {}
            full = 0
            for i in range(-2*q, 2*q):
                x = x0+i*stride
                n, h = 2*y*y-x*x, abs(x)
                full += line[(x-1)//4]
                include = 0 < n < size*size and (
                    h < y or (3*h < 4*y and 9*n < 2*size*size)
                    or (3*h > 4*y and 2*h*16384 > 3*y*16384-2809*size)
                )
                assert include == (i in signed)
                if not include:
                    continue
                direct = signed_half(x, y)
                assert line[(x-1)//4] == direct
                stats["selected"] += 1
                if x % 3 == 0:
                    assert direct == 0
                    continue
                if n in primes:
                    copies[n] += 1
                true[i] = multiplicities(x, y, n)[0]
                assert true[i] == direct % 2
            weights = {i: line[(x0+i*stride-1)//4] for i in signed}
            odd = sum(true.values()) % 2
            assert sum(weights.values()) % 2 == odd
            stats["starts"] += 1
            stats["whole cone"] += full % 2 != odd
            stats["lost sign"] += sum(w for i, w in weights.items() if i >= 0) % 2 != odd
            stats["lost last"] += sum(w for i, w in weights.items() if signed[i] < 2) % 2 != odd
            if not odd:
                continue
            for ranking in (False, True):
                active = sorted(true)
                step = 1
                while len(active) > 1:
                    if ranking:
                        split = active[len(active)//2]
                        test = [i for i in active if i < split]
                        read = sum(w for i, w in weights.items() if active[0] <= i < split)
                    else:
                        step *= 2
                        test = [i for i in active if i % step == active[0] % step]
                        read = sum(w for i, w in weights.items() if i % step == active[0] % step)
                    assert read % 2 == sum(true[i] for i in test) % 2
                    active = test if read % 2 else [i for i in active if i not in test]
                    stats["child reads"] += 1
                assert true[active[0]]
                stats["decodes"] += 1
    assert copies == expected
    stats["distinct per shape"] += len(copies)
    stats["prime copies"] += sum(copies.values())
    return stats


if __name__ == "__main__":
    scan()
    replay_price()
    total = Counter()
    for wheel, width in product((1, 5, 7), (3, 5, 8)):
        total.update(physical(wheel, width))
    print("Physical", dict(total))
