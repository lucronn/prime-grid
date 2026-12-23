"""A coprime norm split, its content weights and a certified surrogate anchor."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

from flint import arb, ctx

from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels, spin
from quadratic_line_radius_strip_singular_grid_cmspinmass import (
    chi8, epsilon, mobius_terms, primes,
)
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors
from quadratic_line_radius_strip_singular_grid_cmspinzerochild import bit, packet


def density(cutoff, degree):
    small = primes(cutoff)
    direct = arb(1)
    for p in small:
        if p > 5 and chi8(p) == 1:
            sign = epsilon(p)
            direct *= 1-arb(2*sign)/(p*(p+sign))

    @cache
    def log_l(t, sign_power, twist):
        def character(a):
            return epsilon(a)**sign_power*chi8(a)**twist

        value = sum(character(a)*arb(t).zeta(arb(a)/40) for a in range(1, 40)
                    if gcd(a, 40) == 1)/40**t
        for p in small:
            if p not in (2, 5):
                value *= 1-arb(character(p))/p**t
        return value.log()

    twin = {sign: [2, -sign] for sign in (-1, 1)}
    tail = arb(0)
    for n in range(2, degree+1):
        coeff = {}
        for sign, sums in twin.items():
            sums.append(sign*(2*sums[-2]-sums[-1]))
            coeff[sign] = (-sign)**n-sums[-1]
        for j in range(1, degree//n+1):
            mu = mobius_terms(j).get(j, 0)
            if not mu:
                continue
            t = n*j
            for parity in (0, 1):
                weight = coeff[1]+(-1)**parity*coeff[-1]
                odd = parity*j % 2
                pair = log_l(t, odd, 0)+log_l(t, odd, j % 2)
                tail += mu*weight*pair/(4*t)
    error = 12*cutoff*(arb(2)/cutoff)**(degree+1)/(1-arb(2)/cutoff)
    result = direct*(tail+arb(0, error.upper())).exp()
    assert result.rad() < arb(2)**-120
    print("Euler product", cutoff, degree, result.str(40))
    return result


def anchor():
    ctx.prec = 192
    first = density(61, 28)
    second = density(127, 22)
    assert first.overlaps(second)
    rough = arb(1)
    for p in primes(4096):
        if p <= 5 or pow(2, (p-1)//2, p) != 1:
            continue
        sign = 1 if pow(-10, (p-1)//2, p) == 1 else -1
        rough *= 1-arb(2*sign)/(p*(p+sign))
    assert abs((second/rough).log()) < arb(3)/4096
    scaled = second*(1 << 52)
    initial = int((scaled+arb("0.5")).floor().unique_fmpz())
    assert abs(scaled-initial)+arb(2)**-26 < arb("0.5")
    old = 4263499461415770
    assert abs(initial-old-23*(1 << 42))*80 < 1 << 42
    assert 9*(166490646-55496582+2)*65000 < 1 << 46
    print("Anchor, direct product through 4096", initial, rough.str(20))


def reflect(a, b, c0, e0, low, high, bound, j, stats):
    """Pair hits on the zero parent, using a separate reflection in each class at five."""
    d = a*a-2*b*b
    z0 = a*c0+2*b*e0
    stride = 2 << j
    first = low+((1-z0)*pow(d, -1, stride)-low) % stride
    step = 5*stride
    for start in range(first, min(high+1, first+step), stride):
        if (bound-(z0+d*start)**2) % 5 not in (2, 3):
            continue
        last = (high-start)//step
        w = a*e0-b*c0-2*a*b*start
        slope = 2*a*b*step
        pole = w*pow(slope, -1, d) % d
        center = last+d-(last-2*pole) % (2*d)
        fringe = min(last+1, abs(center-last))
        unpaired = 0
        for i in range(last+1):
            pair = center-i
            if 0 <= pair <= last:
                assert (pair-i) % 2 and gcd(d, w-slope*i) == gcd(d, w-slope*pair)
            else:
                unpaired += 1
        assert unpaired == fringe <= d
        stats["rows"] += 1
        stats["paired positions"] += last+1-fringe
        stats["remaining positions"] += fringe
        if d > 1:
            stats["paired above one"] += last+1-fringe


def generators(k, stats):
    """Generate d and its root first, then visit only the signed points in the disk."""
    scale = 2 << k
    bound = 2*scale**2
    radius = isqrt(bound-1)
    rows = set()
    counts = Counter()
    for a in range(1, isqrt(2*radius)+1, 2):
        for b in range(-(a//2), a//2+1):
            d = a*a-2*b*b
            if d > radius or gcd(a, b) != 1:
                continue
            stats["generators"] += 1
            c0 = scale*pow(b, -1, a) % a
            e0 = (scale-b*c0)//a
            z0 = a*c0+2*b*e0
            end = isqrt(bound-d*d-1)
            low = -((end+z0)//d)
            high = (end-z0)//d
            start = low+((1-z0)*d-low) % 4
            if start <= high:
                for j in (1, 3):
                    reflect(a, b, c0, e0, low, high, bound, j, stats)
            for t in range(start, high+1, 4):
                c, e = c0+a*t, e0-b*t
                z = z0+d*t
                n = bound-z*z
                f = 2*e*e-c*c
                assert a*e+b*c == scale and a*c+2*b*e == z and z % 4 == 1
                assert d*f == n and d < f and gcd(c, e) == 1
                assert (z, d) not in rows
                rows.add((z, d))
                g = gcd(d, a*e-b*c)
                assert g == gcd(d, f)
                stats["clipped"] += 1
                stats["overlaps"] += g > 1
                if g == 1 and n % 5 in (2, 3):
                    counts[z] += epsilon(d)
                    stats["coprime selected"] += 1
    return rows, counts


def histograms(k, stats):
    rows, counts = generators(k, stats)
    raw, primitive, weighted = Counter(), Counter(), Counter()
    for signs in product((1, -1), repeat=k):
        t, z, b = spin(signs, False)
        content = gcd(t, b)
        raw[z] += 1
        primitive[z] += content == 1
        weighted[z] += sum(mu*epsilon(q) for q, mu in mobius_terms(content).items())
        stats["words"] += 1

    width = 1 << (k+1)
    logs = {pow(5, y, 4*width): y for y in range(width)}
    goal, surrogate = [0]*width, [0]*width
    for z, n in raw_labels(2*k+1):
        for d in divisors(n):
            if d*d < n:
                rows.remove((z, d))
        support = factors(n)
        inert = [e for p, e in support if epsilon(p) == -1]
        expected = prod(1+epsilon(p)**e for p, e in support)//2
        assert counts[z] == weighted[z] == expected
        debit = int(bool(inert) and all(e % 2 == 0 for e in inert))
        assert expected-primitive[z] == debit << (len(support)-1)
        assert (expected-primitive[z]) % 2 == 0
        stats["labels"] += 1
        stats["changed counts"] += debit
        stats["raw parity errors"] += (raw[z]-primitive[z]) % 2
        y = logs[z % (4*width)]
        goal[y] += primitive[z]
        surrogate[y] += expected
    assert not rows
    return goal, surrogate


def levels(histogram, k):
    result = {k+1: histogram}
    for j in range(k, 0, -1):
        finer = result[j+1]
        result[j] = [x+y for x, y in zip(finer, finer[1 << j:])]
    return result


def decode(k, stats):
    truth, weighted = (levels(row, k) for row in histograms(k, stats))
    p = 3
    while max(0, k-p-1)+int(k-1 > p) >= 1 << (p-3):
        p += 1
    mask = (1 << (p+2))-1
    for wrong in (False, True):
        initial = truth[1] if wrong else weighted[1]
        state = [packet(n, k-1-p, p) for n in initial]
        for j in range(2, k+2):
            half = 1 << (j-1)
            next_state = [0]*(2*half)
            for y in range(half):
                delta = weighted[j][y]-weighted[j][y+half]
                pulse = packet(delta, k+1-j-p, p)
                next_state[y] = (state[y]+pulse) & mask
                next_state[y+half] = (state[y]-pulse) & mask
                if not wrong:
                    stats["increments"] += 1
                    stats["negative"] += delta < 0
            state = next_state
            if j >= k-3:
                for value, count in zip(state, truth[j]):
                    mismatch = bit(value, p+j-k) != count % 2
                    if wrong:
                        stats["wrong anchor errors"] += mismatch
                    else:
                        assert not mismatch
                        stats["decoded"] += 1


def sizes():
    k = 166490646
    h = 2*k+3
    small = 1 << 17
    assert 2*h < small*(1 << 13)
    assert 13*small*19+h < 19230000*19
    assert k-55496583+19230000+3 < k-5
    assert k//2 > 128 and k-1 > k-55496583


if __name__ == "__main__":
    for lo, hi in ((5, 8), (9, 11)):
        totals = Counter()
        for length in range(lo, hi+1):
            decode(length, totals)
        print(lo, hi, dict(totals))
    sizes()
    anchor()
