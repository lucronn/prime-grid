"""Independent incidence counts, short directions, local weights and zero runs."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt, lcm, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch import angular_floor, at_least, conic_points, eliminant
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest import LOG_LO


def directions():
    stats = Counter()
    for h in range(6, 13):
        modulus = 1 << h
        unit = 1 << ((h+1)//2)
        j = modulus//(2*unit)
        for p in (1, 5, 11):
            charts = [(r, s) for r in range(1, unit, 2) for s in range(1, unit, 2)
                      if (r*r+6*s*s+p*p) % (2*unit) == 0]
            assert len(charts) == unit and unit**2 % modulus == 0
            for r, s in charts:
                rhs = (-p*p-r*r-6*s*s)//(2*unit)
                for x in range(j):
                    for y in range(j):
                        exact = ((r+unit*x)**2+6*(s+unit*y)**2+p*p) % modulus == 0
                        assert exact == ((r*x+6*s*y-rhs) % j == 0)
                        stats["affine tests"] += 1
            for x in range(-5, 6):
                for y in range(-5, 6):
                    if not ((x | y) & 1):
                        continue
                    for e in (0, 1, 2):
                        eta = min(j, 1 << e)
                        reduced = j//eta
                        hits = [(r, s) for r, s in charts if (r*x+6*s*y) % reduced == 0]
                        assert len(hits) <= 64*eta
                        stats["directions"] += 1
                        for r, s in hits:
                            if reduced >= 4:
                                assert x % 4 == 2 and y % 2
                                slope = -3*y*pow(x//2, -1, reduced) % reduced
                                assert (r-s*slope) % (reduced//2) == 0
                                stats["extra bit fails"] += (r-s*slope) % reduced != 0
                        for depth in (1, 2, unit.bit_length()-1):
                            v = 1 << depth
                            m = min(reduced, v)
                            for r, s in hits:
                                assert (r % v*x+6*(s % v)*y) % m == 0
    assert stats["extra bit fails"]
    print("Low charts", dict(stats))


def odd_cases(p, x, y):
    if p == 1 or (x % p == 0 and y % p == 0):
        return 0
    return x*pow(y, -1, p*p) % (p*p)


def rotated():
    stats = Counter()
    # Rotate the Euclidean coordinates (x,sqrt(6)y) toward (1,sqrt(6)slope).
    # The squared comparisons use integers throughout.
    for p in (1, 5, 11):
        for modulus in (1, 2, 8):
            for slope in (0, 1, 3):
                points = defaultdict(list)
                for x in range(-28, 29):
                    for y in range(-12, 13):
                        if not x and not y:
                            continue
                        if (x+6*y) % modulus or (x*x+6*y*y) % (p*p):
                            continue
                        assert x*x+6*y*y >= p*p
                        case = odd_cases(p, x, y)
                        if case:
                            assert (case*case+6) % (p*p) == 0
                        points[case].append((x, y))
                assert len(points) <= 3
                for group in points.values():
                    for a, b in ((1, 13), (17, 1), (5, 5), (10, 12)):
                        norm = 1+6*slope*slope
                        box = [(x, y) for x, y in group
                               if (x+6*slope*y)**2 <= a*a*norm
                               and 6*(y-slope*x)**2 <= b*b*norm]
                        if not box:
                            continue
                        x0, y0 = box[0]
                        areas = [x0*y-y0*x for x, y in box]
                        assert all(v % (p*p*modulus) == 0 for v in areas)
                        if any(areas):
                            assert len(box) <= 1+F(8*a*b, p*p*modulus)
                            stats["spanning"] += 1
                        else:
                            assert len(box)*p <= 2*(a+b)
                            stats["lines"] += 1
                        stats["vectors"] += len(box)
    print("Rotated boxes", dict(stats))


def incidence():
    stats = Counter()
    for p in (1, 5, 11):
        for lo, hi in ((0, 2), (1, 1), (2, 0)):
            for slot in (0, 5, 7):
                # k=0..7, grouped by visible outer bits of the three-bit draw.
                center = 96*(120-17*slot)+79
                for low in range(1 << lo):
                    for high in range(1 << hi):
                        k0 = (high << (3-hi))+low
                        step = 1 << lo
                        n0 = p*p*(center+96*k0)
                        stride = p*p*96*step
                        direct = Counter()
                        intervals = Counter()
                        for j in range(2):
                            n = n0+j*stride
                            for a, b in conic_points(n):
                                for ell in range(5):
                                    index = angular_floor(n, a, b, 4-ell)
                                    direct[ell, b % (1 << ell), index] += 1
                        # Enumerate the shell by a first, recovering the height
                        # from the exact residual and comparing angular edges.
                        for a in range(1, isqrt(n0+stride)+1, 2):
                            first = isqrt(max(0, (n0-1-a*a)//6))+1
                            last = isqrt((n0+stride-a*a)//6)
                            for b in range(first, last+1):
                                n = a*a+6*b*b
                                if (n-n0) % stride:
                                    continue
                                for ell in range(5):
                                    bits = 4-ell
                                    index = sum(at_least(n, a, b, bits, edge)
                                                for edge in range(1, (1 << bits)+1))
                                    intervals[ell, b % (1 << ell), index] += 1
                        assert direct == intervals
                        stats["tables"] += 1
                        stats["point cells"] += sum(direct.values())
                        stats["nonempty cells"] += len(direct)
    # P(a,b)=1+a has a root on the opposite branch of the conic of norm 7.
    value, left, right = eliminant(7, 1, [1, 1, 0, 0, 0])
    assert value == 0 and left+right != 0 and left-right == 0
    print("Mixed shell counts", dict(stats), "opposite branch rejected")


def local():
    # Exact inversion on a truncated divisor-closed set.
    primes = (11, 13, 17, 19, 23)
    divisors = {}
    for size in range(len(primes)+1):
        for subset in combinations(primes, size):
            d = prod(subset)
            if d <= 220:
                divisors[d] = ((-1)**size, prod(p-1 for p in subset))
    g = sum(F(1, phi) for _, phi in divisors.values())
    weights = {d: d*sign/g*sum(F(1, phi) for r, (_, phi) in divisors.items() if r % d == 0)
               for d, (sign, _) in divisors.items()}
    assert weights[1] == 1 and max(map(abs, weights.values())) == 1
    square = sum(x*y/lcm(d, e) for d, x in weights.items() for e, y in weights.items())
    assert square*g == 1
    for levels in (1, 2, 3):
        for hits in range(9):
            even = sum((-1)**i*comb(hits, i) for i in range(2*levels+1))
            odd = even-comb(hits, 2*levels)
            assert odd <= (hits == 0) <= even
    for count in (64, 256):
        upper = count*5100/(83000000*LOG_LO)
        grh = count*5100/((332981292-33)*LOG_LO)
        print("Local", count, "unconditional", float(upper), "GRH", float(grh))
    print("Selberg terms", len(divisors), "Bonferroni cases", 27)


def recurrence():
    # Check all scalar binary sequences generated by orders 1..3 and every
    # seed, including noninvertible transitions with an initial transient.
    stats = Counter()
    for order in (1, 2, 3, 4):
        for seed in range(1 << order):
            for mask in range(1 << order):
                seq = [(seed >> i) & 1 for i in range(order)]
                for i in range(96):
                    seq.append(sum(seq[i+j] for j in range(order) if mask >> j & 1) % 2)
                for moduli in ((3, 5), (3, 7), (3, 5, 7)):
                    if all(any(not any(seq[i:i+order*q:q]) for i in range(order, order+q))
                           for q in moduli):
                        assert order >= 1 << len(moduli) or not any(seq[order:])
                        stats["zero classes"] += 1
                    stats["tests"] += 1
    # Repeated directions cannot supply two independent coordinates.
    assert gcd(3, 9) != 1
    bad = [int(i % 3 != 0) for i in range(64)]
    assert all(bad[i+2] == bad[i] ^ bad[i+1] for i in range(62))
    assert all(not any(bad[q::q]) for q in (3, 9)) and any(bad[2:])
    print("Zero progressions", dict(stats), "dependent-modulus exception")


if __name__ == "__main__":
    directions()
    rotated()
    incidence()
    local()
    recurrence()
