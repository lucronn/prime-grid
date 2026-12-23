"""Fixed-shift parity gaps on the whole physical row and checks of two finite obstructions."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import SCALE, ceiling, up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair import HEIGHTS, LEVEL, SLICES, bins, coefficient, estimates
from structure import primes_through


def words():
    stats = Counter()
    for length in (2, 4, 8, 16):
        half = length//2
        mask = (1 << half)-1
        for word in range(1 << length):
            difference = (word & mask) ^ (word >> half)
            value = word
            for rank in range(length+1):
                if value == 0:
                    break
                value ^= (value >> 1) | ((value & 1) << (length-1))
            assert value == 0 and (rank <= half) == (difference == 0)
            projection = (word & mask)*((1 << half)+1)
            assert (word ^ projection).bit_count() == difference.bit_count()
            if length <= 8:
                best = min((word ^ (v*((1 << half)+1))).bit_count() for v in range(1 << half))
                assert best == difference.bit_count()
                stats["exhaustive nearest"] += 1
            stats["words"] += 1
            stats["proper periods"] += int(rank <= half)
    print("Cyclic", dict(stats))


def physical(wheel, k, d, s):
    stats = Counter()
    size, step, width = wheel << k, wheel << d, 1 << s
    stride = size//width
    lifts = stride//step
    assert lifts >= 1 and lifts & (lifts-1) == 0
    stats["no free bit"] += int(lifts == 1)
    primes = set(primes_through(2*size*size))
    series = factor(size//2)
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        coeff = coefficients(series, y)[0]
        root, double, positive, occupied = Counter(), Counter(), Counter(), Counter()
        for e, weight in coeff.items():
            x = 4*e+1
            root[x % stride] += weight
            double[x % (stride//2)] += weight
            if x > 0:
                positive[x % stride] += weight
            occupied[x % stride] += weight % 2
        for base in range(1, step, 4):
            if (base*base-2*y*y-1+(1 << d)) % (2 << d) or gcd(2*y*y-base*base, wheel) > 1:
                continue
            data = []
            for j in range(lifts):
                x0 = base+j*step
                marked = prime_count = credit = bad = 0
                for i in range(-2*width, 2*width):
                    x = x0+i*stride
                    n = 2*y*y-x*x
                    if n <= 0 or x % 3 == 0:
                        continue
                    bit = multiplicities(x, y, n)[0]
                    assert bit == coeff[(x-1)//4] % 2
                    marked += bit
                    if n in primes:
                        assert bit
                        prime_count += 1
                        h = abs(x)
                        credit += n < size*size and (
                            h < y or (3*h < 4*y and 9*n < 2*size*size)
                            or (3*h > 4*y and 2048*h > 3072*y-175*size)
                        )
                    else:
                        bad += bit
                assert marked == occupied[x0] and marked % 2 == root[x0] % 2
                data.append((marked % 2, prime_count, credit, bad))
                stats["omitted sign"] += (positive[x0] ^ marked) & 1
                stats["nonempty error"] += (marked > 0) != marked % 2
                stats["physical starts"] += 1
            for j, (left, np, cp, bp) in enumerate(data):
                for bit in range(lifts.bit_length()-1):
                    jump = 1 << bit
                    assert (j ^ jump) in ((j+jump) % lifts, (j-jump) % lifts)
                    stats["toggle covers"] += 1
                for t in range(1, lifts):
                    right, nq, cq, bq = data[(j+t) % lifts]
                    changed = left ^ right
                    assert changed >= (cp+cq)*(2-np-nq)-bp-bq
                    unwrapped = base+(j+t)*step
                    assert right == root[unwrapped % stride] % 2
                    if j+t >= lifts:
                        # Erroneously treat a cyclically wrapped read as a missing row.
                        stats["lost wrap"] += right
                    if t == lifts//2:
                        assert changed == double[(base+j*step) % (stride//2)] % 2
                        stats["half shifts"] += 1
                    stats["fixed shifts"] += 1
                    stats["changed"] += changed
    return stats


def exp_bounds(x):
    total = term = F(1)
    for i in range(1, 81):
        term *= x/i
        total += term
    return total, total+term*x/(81-x)


def collisions():
    maximum = 3_435_000
    assert 54_952_291+20 < maximum*16
    for count, upper in ((maximum, F(467, 100)), (528000*maximum, F(18))):
        lo, hi = exp_bounds(upper)
        assert (1+F(count-1, 32768))*F(32768, 32767) < lo
        if count == maximum:
            assert (hi-1)/upper < 23
    assert 9*18*23 == 3726
    stats = Counter()
    residual = [p for p in primes_through(65700) if p > 65536 and p % 8 in (1, 7)]
    assert len(residual) >= 3
    u = 1 << 60
    for t in (1, u//2, u-1, prod(residual[:3]), (-3*u) % prod(residual[:3])):
        assert 0 < t < u
        places = defaultdict(list)
        for p in residual:
            start = -t*pow(u, -1, p) % p
            for m in range(start+up(-264000-start, p)*p, 264000, p):
                places[m].append(p)
        assert sum(map(len, places.values())) <= 9*len(residual)
        excess = F(0)
        for m, factors in places.items():
            exact = [p for p in residual if (m*u+t) % p == 0]
            assert exact == factors
            excess += prod(F(p, p-1)**2 for p in factors)-1
            stats["multiple"] += len(factors) >= 2
            stats["nontrivial gaps"] += 1
        assert excess < 3726
    assert stats["multiple"] > 0
    print("Collision controls", dict(stats))


def bounds(q, r, half_credit):
    first, pair, false, _ = estimates(q, r, LEVEL)
    if half_credit:
        first = int(first*(F(1, 2)+F(2, 9)-F(1, 1 << 127))/(F(11, 9)-F(1, 1 << 127)))
    cross = mixed = 0
    for i, (c, f) in enumerate(bins(q, r)):
        if half_credit:
            bottom = q*(r+(1-r)*F(i, SLICES))
            top = bottom+q*(1-r)/SLICES
            upper = -int(-top//1)
            old = isqrt(max(0, int(2*bottom**2-q*q)))
            new = min(int(bottom), isqrt(max(0, int(2*bottom**2-F(q*q, 2)))))
            assert old <= new <= upper
            c += 2*(up(2*(upper-new), 3)-up(2*(upper-old), 3))
        cross += c*(f-1)
        mixed += c*(f+1+3726)
    cost = coefficient(LEVEL)/SLICES
    same = ceiling(cost*cross*F(65537, 65536)**2+F(1, 1 << 256))
    if not half_credit:
        assert same == pair
    other = ceiling(cost*mixed+F(1, 1 << 256))
    return first, same, other, false


def price():
    for q, r, narrow in ((65536, HEIGHTS[0], False), (176000, HEIGHTS[2], False),
                         (176000, HEIGHTS[2], True)):
        a, b, c, f = bounds(q, r, narrow)
        doubled, same, _, bad = bounds(2*q, r, narrow)
        half = doubled-same-bad
        mixed = 2*(a-b-c-f)
        print("Price", q, narrow, *(float(v/SCALE) for v in (a, b, c, f, mixed, half)))
        if narrow or q == 65536:
            assert mixed*1000 > SCALE*(1 if narrow else 4)
            assert half*1000 > SCALE*(1 if narrow else 4)
            draws = 151 if narrow else 386
            miss = power_bound(SCALE-half//2, draws, SCALE, True)
            print("Any error over fixed draws", draws, float((SCALE-miss)/SCALE))


def toggles():
    q, r = 176000, HEIGHTS[2]
    first, _, false, _ = estimates(q, r, LEVEL)
    beta, alpha = 2*r*r, F(1, 5)
    first = int(first*(alpha-beta)/(F(11, 9)-F(1, 1 << 127)))
    cross = mixed = 0
    for i, (_, f) in enumerate(bins(q, r)):
        lo = q*(r+(1-r)*F(i, SLICES))
        hi = lo+q*(1-r)/SLICES
        inner = min(int(lo), isqrt(max(0, int(2*lo*lo-alpha*q*q))))
        radius = 2*hi*hi-beta*q*q
        outer = min(-int(-hi//1), 1+isqrt(-int(-radius//1)-1))
        c = 2*up(2*max(0, outer-inner), 3)
        cross += c*(f-1)
        mixed += c*(f+1+3726)
    cost = coefficient(LEVEL)/SLICES
    same = ceiling(cost*cross*F(65537, 65536)**2+F(1, 1 << 256))
    other = ceiling(cost*mixed+F(1, 1 << 256))
    gap = 2*(first-same-2*other-false)
    assert gap*10**6 > 275*SCALE
    print("Toggle", *(float(v/SCALE) for v in (first, same, other, gap)), gap*54952289//SCALE)


def first_digit():
    # Along a time progression with step three, choose one local component per slot.
    primes = (17, 23)
    modulus = prod(primes)
    offsets = []
    for i, p in enumerate(primes):
        rho = next(r for r in range(p*p) if (r*r-2) % (p*p) == 0)
        offsets.append(5+32*i+10*rho)
        assert pow(p-3, (p-1)//2, p) == p-1
        assert all((a*a+3*b*b) % p for a, b in product(range(p), repeat=2) if a or b)
    start = next(j for j in range(modulus)
                 if all((off+24*j) % p == 0 for off, p in zip(offsets, primes)))
    beta = []
    for off, p in zip(offsets, primes):
        lifts = [k for k in range(p) if (off+24*(start+modulus*k)) % (p*p) == 0]
        assert len(lifts) == 1
        beta.extend(lifts)
    bases = {sum(flag*(modulus//p) for flag, p in zip(flags, primes)) % modulus
             for flags in product((0, 1), repeat=2)}
    assert len(bases) == 4
    blocked = 0
    for k in range(modulus):
        values = [off+24*(start+modulus*k) for off in offsets]
        lifted = [v % (p*p) == 0 for v, p in zip(values, primes)]
        assert lifted == [(k-b) % p == 0 for b, p in zip(beta, primes)]
        assert all(v % p == 0 for v, p in zip(values, primes))
        blocked += not any(lifted)
    assert blocked == prod(p-1 for p in primes)
    print("First digit", start, beta, len(bases), blocked, modulus)


def form(g):
    return sum(h*h-h*k+k*k for h, k in (g[:2], g[2:]))


def matrix(g):
    i, j, r, s = g
    return 2*i-j, 2*j-i, 2*r-s, 2*s-r


def pi(g):
    i, j, r, s = g
    return r-i, s-j, r+i, s+j


def dot(g, h):
    return sum(i*j for i, j in zip(g, h))


def isolation():
    # Check the height hyperplane and the tangent condition on actual raw pairs.
    stats = Counter()
    for m in (4, 8):
        cells = defaultdict(list)
        coordinates = [(u, v, u*u+v*v, v*v+2*u*v-u*u)
                       for u in range(-23, 24, 4) for v in range(-22, 23, 2)]
        for (u, v, a, b), (c, w, e, f) in product(coordinates, repeat=2):
            y, x = (a+3*e)//2, (b-3*f)//2
            if y >= 256 or y % 3 == 0:
                continue
            assert x % 4 == 1
            z = (u+v+c-w)//2
            gamma = (v+c-z, c+w, z, c-w)

            assert form(gamma) == y and dot(matrix(pi(gamma)), gamma) == 2*x
            key = y, x % (m*m), u % m, v % m
            for other, other_c, other_w in cells[key]:
                assert (c-other_c) % m == (w-other_w) % m == 0
                delta = [h-k for h, k in zip(other, gamma)]
                assert all(t % m == 0 for t in delta)
                p = [t//m for t in delta]
                assert dot(matrix(p), gamma) == -m*form(p)
                assert dot(matrix(pi(p)), gamma) % m == 0
                stats["companions"] += 1
                stats["even content"] += gcd(*p) % 2 == 0
            cells[key].append((gamma, c, w))
            stats["points"] += 1
    assert stats["companions"] and stats["even content"]
    k, d, l, v = 166490646, 111490646, 50975800, 13936194
    scale, precision = k//2-55745324, d-55745324
    assert 14+4*v-precision == -532
    maximum = max(16+3*scale-precision, 6+2*scale-2*v)
    assert maximum == 27127616
    assert 9+23+2*k-6*l+33+maximum-(4*scale-precision) == -501
    relaxed = 4*(k//2-l-4)-2*l
    assert relaxed == 27126476 and relaxed-6781776 == 20344700
    print("Height", dict(stats), relaxed, relaxed-6781776)


if __name__ == "__main__":
    words()
    aggregate = Counter()
    for shape in ((1, 7, 3, 2), (5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3),
                  (5, 7, 4, 2), (1, 9, 3, 2)):
        aggregate.update(physical(*shape))
    print("Rows", dict(aggregate))
    collisions()
    first_digit()
    isolation()
    price()
    toggles()
