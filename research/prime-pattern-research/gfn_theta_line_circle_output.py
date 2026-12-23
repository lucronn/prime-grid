"""Completion margins, annulus controls and prices of a Gaussian output stream."""

from decimal import Decimal as D, localcontext
from math import gcd, isqrt, prod

from gfn_theta_line_circle_fourier import characters, combined
from gfn_theta_line_lift_price import BITS, DAY, K, LOG_H, PANEL, TARIFF, YEAR, debit, score
from gfn_theta_line_linear import FLOOR, rate


HAT = 166_096_240
RECORD = 332_193_024
TRAFFIC = 8*320*10**9
MEAN = D("1.000223")


def margins(shift, height=166_096_403, powers=2):
    f_upper = height+1+shift+26*powers
    start_bits = LOG_H-26-f_upper-3-1
    modulus_bits = f_upper+27
    loss = max((modulus_bits+1)//2, HAT-56_000_000)
    return start_bits, modulus_bits, start_bits-loss


def physical():
    assert K < 2**24 and 112_000_000-43_000_000+96_987_712 < 166_096_403-48
    assert 2*((BITS+1)//2-HAT+4) < 370
    assert HAT+(BITS+1)//2+7 < LOG_H-27-110
    assert 370+201+4096+110 < 5000
    assert 2*((BITS+1)//2)+23 <= RECORD and RECORD % 64 == 0
    assert 2**23 > PANEL
    for args in ((43_000_000,), (49_000_000, 160_096_403, 462_000),
                 (52_000_000, 166_096_403, 5), (55_000_000,), (56_000_000,)):
        starts, modulus, gap = margins(*args)
        print("Shift, supply, modulus, completion margin", args[0], starts, modulus, gap)
        assert modulus < 2**28
        if args[0] == 56_000_000:
            assert gap < 0
            continue
        assert gap >= 5000 and starts >= 111_073_000
    for index, threshold in ((2, 5000), (0, 111_073_000)):
        low, high = 43_000_000, 56_000_000
        while high-low > 1:
            mid = (low+high)//2
            if margins(mid)[index] >= threshold:
                low = mid
            else:
                high = mid
        print("Last passing shift", low, margins(low), margins(high))
    assert BITS-166_096_403-43_000_000-3 < 123_096_433
    assert 111_073_000-24_000_000 > 87_000_000
    assert 4+128*26-4096+57 < -700
    assert 98_000_000+11_853_571 < 111_073_000-700
    assert 111_072_225+3 < 111_073_000-700


def tent(x, width):
    return max(0, width-abs(x))


def fourier():
    for modulus, target, width in ((24, 17, 3), (40, 9, 7), (48, 17, 5), (72, 41, 8)):
        roots = characters(modulus)
        spectrum = [abs(sum(roots[a*j % modulus] for j in range(width)))**2
                    / (width*modulus) for a in range(modulus)]
        kernel = {(a, b): combined(modulus, target, a, b)[0]*ca*cb
                  for a, ca in enumerate(spectrum) for b, cb in enumerate(spectrum)}
        assert abs(kernel[0, 0] - width**2/modulus**2*combined(modulus, target, 0, 0)[0]) < 1e-8
        misses = 0
        for cx, cy in ((0, 0), (1, 2), (-3, 5), (modulus-1, 2*modulus+3)):
            direct = sum(tent(x-cx, width)*tent(y-cy, width)
                         for x in range(cx-width, cx+width+1)
                         for y in range(cy-width, cy+width+1)
                         if (x*x+y*y-target) % modulus == 0)
            total = dropped = 0
            for (a, b), entry in kernel.items():
                value = entry*roots[(-a*cx-b*cy) % modulus]
                total += value
                if (a == 0) != (b == 0):
                    dropped += value
            assert abs(total*width**2-direct) < 1e-7
            misses += abs(dropped) > 1e-7
        assert misses
        print("D, frequencies per hat, omitted-axis errors", modulus, len(kernel), misses)


def annulus(modulus, start, count, width):
    end = start+count*modulus
    height = isqrt(end-1)
    signed = [(x, y) for x in range(-height, height+1) for y in range(-height, height+1)
              if start <= x*x+y*y < end and (x*x+y*y-start) % modulus == 0]
    pairs = [(x, y) for x, y in signed if x > 0 and y > 0 and x % 2]
    assert len(signed) == 8*len(pairs) and len(pairs)
    assert len([x for x, y in signed if x % 2]) == 4*len(pairs)
    per_circle = []
    for n in range(start, end, modulus):
        for x in range(1, isqrt(n)+1, 2):
            y = isqrt(n-x*x)
            if x*x+y*y == n:
                per_circle.append((x, y))
    assert sorted(per_circle) == pairs
    limit = height//width+2
    below = above = 0
    for i in range(-limit, limit+1):
        for j in range(-limit, limit+1):
            a, b = i*width, j*width
            low = max(0, abs(a)-width)**2 + max(0, abs(b)-width)**2
            high = (abs(a)+width)**2 + (abs(b)+width)**2
            if low >= end or high < start:
                continue
            mass = sum(tent(x-a, width)*tent(y-b, width)
                       for x in range(a-width+1, a+width)
                       for y in range(b-width+1, b+width)
                       if (x*x+y*y-start) % modulus == 0)
            above += mass
            if low >= start and high < end:
                below += mass
    assert below < len(signed)*width**2 < above
    assert any(x*x+y*y == start for x, y in signed)
    assert any(end-x*x == isqrt(end-x*x)**2 for x in range(isqrt(end)+1))
    print("D, starts, inner, signed, outer", modulus, count, below/width**2, len(signed), above/width**2)


def labels():
    lost = 0
    for primes, shift, starts in (((5,), 7, 9), ((5, 7), 8, 8), ((5, 7, 11), 10, 6)):
        factor = prod(primes) << shift
        first = 1 if factor % 3 == 1 else 5
        total = hits = ordinary = primitive = 0
        for k in range(1, primes[-1]+1, 3):
            for i in range(starts):
                n = 1+factor*(first+6*i)*k
                assert n % 3 == 2 and 2*n < 1 << (3*shift)
                pairs = []
                for x in range(1, isqrt(n)+1, 2):
                    y = isqrt(n-x*x)
                    if x*x+y*y == n:
                        pairs.append((x, y))
                prime = all(n % d for d in range(2, isqrt(n)+1))
                clean = sum(gcd(x, y) == 1 for x, y in pairs)
                assert clean % 2 == int(prime)
                hits += prime
                total += 1
                ordinary += len(pairs)
                primitive += clean
        lost += ordinary-primitive
        print("Wheel, slots over starts, primes, ordinary, primitive", primes[-1], total, hits, ordinary, primitive)
    assert lost > 0


def prices():
    proof = 2*TARIFF*(2*BITS-112_000_000)
    left = YEAR-75*DAY-2*proof
    charge = MEAN*PANEL*RECORD/TRAFFIC
    print("Proof seconds each, expected output seconds upper, available", proof, charge, left)
    for budget in (1_000_000, 100_000):
        for rho in (D(1), D(".99")):
            if budget == 1_000_000:
                bound = score(PANEL, rho, D(".15"))
            else:
                bound = 1-(-PANEL*rate(26, rho)).exp()-debit()
            net = bound-charge/budget
            assert net > FLOOR
            print("Budget, density, output risk, net, remaining", budget, rho,
                  round(charge/budget, 12), round(net, 12), left-budget)


if __name__ == "__main__":
    physical()
    fourier()
    for case in ((24, 17, 4, 2), (48, 17, 7, 3), (72, 41, 5, 4)):
        annulus(*case)
    labels()
    with localcontext() as ctx:
        ctx.prec = 45
        prices()
