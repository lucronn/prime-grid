"""Local generator and modulus isolation in the signed child differences."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspindivstrip import chi
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def generator_roots(radius):
    roots = defaultdict(dict)
    for x in range(1, isqrt(2*radius)+1, 2):
        for y in range(-(x//2), x//2+1):
            d = x*x-2*y*y
            if d > radius or gcd(x, y) != 1:
                continue
            root = x*pow(y, -1, d) % d
            assert (root*root-2) % d == 0 and root not in roots[d]
            roots[d][root] = x, y
    for d in range(1, radius+1, 2):
        support = factors(d)
        active = all(p % 8 in (1, 7) for p, _ in support)
        assert len(roots.get(d, {})) == (1 << len(support) if active else 0)
    return roots


def primitive_weight(n, d):
    return prod(1-chi(p) for p, _ in factors(gcd(d, n//d)))


def census(k, stats):
    scale = 2 << k
    bound = 2*scale**2
    radius = isqrt(bound)
    roots = generator_roots(radius)
    truth = Counter()
    for signs in product((-1, 1), repeat=k):
        u, z, v = spin(signs, False)
        truth[z] += gcd(u, v) == 1
        stats["words"] += 1
    counts, wrong_sign, unfiltered = Counter(), Counter(), Counter()
    for d, family in roots.items():
        clip = isqrt(bound-d*d-1)
        for root, (x, y) in family.items():
            stats["generators"] += 1
            first = -clip+(root*scale+clip) % d
            first += d*((1-first)*d % 4)
            for z in range(first, clip+1, 4*d):
                n = bound-z*z
                assert n % d == 0 and z % 4 == 1 and n > d*d
                a, b = (x*z-2*y*scale)//d, (x*scale-y*z)//d
                assert x*a+2*y*b == z and x*b+y*a == scale
                weight = chi(d)*primitive_weight(n, d)
                unfiltered[z] += weight
                if n % 5 in (2, 3):
                    counts[z] += weight
                    wrong_sign[z] += (y >= 0)*weight
                stats["clipped"] += 1
    logs = log_table(k+1)
    for t in range(1, radius+1, 2):
        z = t if t % 4 == 1 else -t
        n = bound-z*z
        for d in divisors(n):
            if d*d < n:
                assert z*pow(scale, -1, d) % d in roots[d]
                stats["trial"] += 1
        assert counts[z] == truth[z]
        stats["labels"] += 1
        stats["selector errors"] += unfiltered[z] != truth[z]
        stats["one sign errors"] += wrong_sign[z] != truth[z]
    assert stats["clipped"] == stats["trial"]
    for j in range(1, k+2):
        stride = 2 << j
        total = Counter()
        direct = Counter()
        for z in truth.keys() | counts.keys():
            address = logs[z % (4*scale)]
            parent = address % (1 << (j-1))
            origin = pow(5, parent, 2*stride)
            total[parent] += (1-2*((z-origin)//stride % 2))*counts[z]
            direct[parent] += (1-2*((address >> (j-1)) % 2))*truth[z]
        assert total == direct
        stats["parents"] += 1 << (j-1)


def band(stats):
    # Use a short progression at the production ratio X/Y. All cuts are exact.
    s, j = 20, 10
    stride, width = 2 << j, 1 << s
    scale = width*stride
    bound = 2*scale**2
    side = isqrt(width//256)
    for x in range(3*side//8+1, side//2, 2):
        for y in range(2, side//16+1, 2):
            d = x*x-2*y*y
            if any(e > 1 for _, e in factors(d)):
                continue
            assert 17*side*side <= 128*d <= 32*side*side
            radius = isqrt(bound-d*d-1)
            for origin in (1, 5, pow(5, 47, 2*stride)):
                low = -((radius+origin)//stride)
                high = (radius-origin)//stride
                for signed_y in (y, -y):
                    first = low+((scale*x*pow(signed_y, -1, d)-origin)*
                                 pow(stride, -1, d)-low) % d
                    assert 2816 <= 1+(high-first)//d <= 5632
                    selected = []
                    for i in range(first, high+1, d):
                        z = origin+stride*i
                        n = bound-z*z
                        assert n % d == 0 and n > d*d
                        if n % 5 in (2, 3):
                            selected.append((i, n//d))
                    assert 1689 <= len(selected) <= 4096
                    units = [(i, 1) for i, e in selected if gcd(d, e) == 1]
                    assert len(units) >= 512
                    stats["roots"] += 1
                    stats["selected"] += len(selected)
                    stats["units"] += len(units)
                    corrected = [(i, primitive_weight(d*e, d)) for i, e in selected]
                    for hits in (units, corrected):
                        for path in (0, 51, 65535):
                            initial = sum(value for _, value in hits)
                            depth = initial.bit_length()+1
                            current = initial
                            signed = absolute = 0
                            for level in range(depth):
                                mask = (2 << level)-1
                                child = sum(value for i, value in hits if (i ^ path) & mask == 0)
                                delta = (2*child-current) << level
                                signed += delta
                                absolute += abs(delta)
                                if level == 0 and delta == 0:
                                    stats["first cancels"] += 1
                                current = child
                            assert signed == (current << depth)-initial
                            assert absolute >= abs(signed) >= initial
                            stats["paths"] += 1


def constants():
    # Prove isolation with separate CRT classes for generators and moduli.
    shifts = ((0, 1), (0, -1), (0, 5), (0, -5), (2, 0), (-2, 0))
    residues = {3: (0, -1), 5: (0, 1), 7: (0, -5), 11: (-2, 0), 13: (2, 0)}
    assert 2*prod(residues) == 30030
    assert all((x*x-2*y*y) % p for p, (x, y) in residues.items())
    for dx, dy in shifts:
        assert any((x+dx) % p == (y+dy) % p == 0 for p, (x, y) in residues.items())
    fixed = {3: 2, 5: 2, 11: 5}
    classes = prod(sum((x*x-2*y*y) % p == value
                       for x, y in product(range(p), repeat=2))
                   for p, value in fixed.items())
    assert classes == 288 and 2*prod(fixed) == 330
    for h in range(-8, 9):
        if h and (1+h) % 8 in (1, 7):
            assert any((value+h) % p == 0 for p, value in fixed.items())
    loss = 6*(Fraction(1, 49)+Fraction(1, 81)+Fraction(1, 18)-Fraction(1, 121))
    assert loss < Fraction(49, 100)
    # The boundary debit for M >= 2^100 and log M < 2^21.
    assert 1024*30030**2*(1 << 21)*1000 < 1 << 100
    assert 1+Fraction(694*2753536, 4000) < 1 << 19
    assert 256*30030**2 < 1 << 38 and 256*330**2 < classes << 17
    active = [p for p in range(7, 770) if p % 8 in (1, 7) and factors(p) == [(p, 1)]]
    reciprocal = sum(Fraction(1, p) for p in active)
    assert len(active) == 64 and reciprocal < Fraction(552, 1000)
    assert 1689*(1-reciprocal)-3*64 > 512
    assert 2*256*4*Fraction(7, 5) > 2816
    assert 2*256*Fraction(128, 17)*Fraction(10, 7) < 5632
    assert 3*(2816//5) == 1689 and 3*(5632//5+1) < 4096
    for exponent, extra in ((39, 0), (18, 64)):
        debit = Fraction(1, 141 << exponent)
        assert debit > Fraction(1, 1 << (exponent+8))
        assert (debit-Fraction(1, 1 << 56)) > Fraction(1, 1 << (exponent+9))
        print("Capped debit and visit exponent s minus", float(debit), exponent+9+8+extra)
    print("Area loss and reciprocal bound", float(loss), float(reciprocal))


if __name__ == "__main__":
    for lo, hi in ((4, 8), (9, 12)):
        totals = Counter()
        for k in range(lo, hi+1):
            census(k, totals)
        print(lo, hi, dict(totals))
    totals = Counter()
    band(totals)
    assert totals["first cancels"] > 0
    print("Band", dict(totals))
    constants()
