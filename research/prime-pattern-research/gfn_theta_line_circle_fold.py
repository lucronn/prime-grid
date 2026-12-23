"""Gaussian phase, translated two-rank clips and equal-rank mesh controls."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

from gfn_theta_line_circle_section import root, shared


def valuation(value):
    return (value & -value).bit_length()-1


def phase(bits, target, a, t):
    q = 1 << bits
    w = a*a+4*t*t
    square = target*a*a*pow(w, -1, 16*q) % (16*q)
    c = root(square, bits+4)*pow(a, -1, 8*q) % (8*q)
    assert a*c % 8 == 1
    return (c*w-a)//8 % q, c


def transform_checks():
    tests = failures = 0
    for bits, target in product(range(6, 12), (1, 17, -47)):
        q = 1 << bits
        graph = [(root(target-16*y*y, bits+4)-1)//8 for y in range(q)]
        for a, t in ((1, 0), (1, 2), (3, -4), (-5, 6), (7, 16), (1, 1), (0, 1)):
            direct = Counter((a*x+t*y) % q for y, x in enumerate(graph))
            if t % 2 == 0:
                base, _ = phase(bits, target, a, t)
                scale = 1 << (bits//2)
                if bits % 2:
                    terms = {(base-a*q//8) % q: 2*scale}
                else:
                    terms = {base: scale, (base-a*q//4) % q: scale}
                failures += direct[base]-direct[(base+q//2) % q] != sum(terms.values())
                direct.subtract(terms)
            assert all(direct[i] == direct[i+q//2] for i in range(q//2))
            tests += 1
    assert failures
    print("Exact transforms, dropped-phase errors", tests, failures)


def expansion_checks():
    tests = errors = lines = 0
    for bits, target, a, t in product((128, 160, 192), (1, 17), (1, -3), (2, -4, 8)):
        q = 1 << bits
        w = a*a+4*t*t
        base, c = phase(bits, target, a, t)
        step = -3 << ((3*bits+15)//16)
        terms = [(c*t, 2), (a*a*c, 4*w), (-a*a*c*t, w*w),
                 (-a*a*c*(a*a-16*t*t), 4*w**3), (a*a*c*t*(3*a*a-16*t*t), w**4)]
        coeff = [base]
        for degree, (num, den) in enumerate(terms, 1):
            power = den & -den
            coeff.append(num*step**degree//power*pow(den//power, -1, q) % q)
        assert valuation(coeff[5]) == 5*valuation(step)+valuation(t)
        values = []
        for j in range(-7, 12):
            actual, _ = phase(bits, target, a, t+j*step)
            polynomial = sum(z*j**i for i, z in enumerate(coeff))
            assert actual == polynomial % q
            errors += actual != (polynomial-coeff[5]*j**5) % q
            tests += 1
            values.append(actual)
        for jumps in ((1, 1, 1, 1), (2, 1, 3, 2)):
            row = values
            for jump in jumps:
                row = [(y-x) % q for x, y in zip(row, row[jump:])]
            assert {(y-x) % q for x, y in zip(row, row[1:])} == {120*coeff[5]*prod(jumps) % q}
            lines += 1
    assert errors
    print("Taylor, dropped fifth errors, linear differences", tests, errors, lines)


def translation_checks():
    tests = errors = 0
    for r, i, j in product((10, 12), range(8), range(8)):
        if i == j:
            continue
        d = 1 << r
        period = 16*d*d
        common = gcd(1+3*i, 1+3*j)
        u, v = (1+3*j)//common, (1+3*i)//common
        delta = u-v
        power = delta & -delta
        inv = pow(delta//power, -1, period)
        for b, shift in product((-37, -1, 0, 1, 4, 23), (-3, -1, 0, 1, 2)):
            step = shift*d
            y = (b-v*(step//power)*inv) % period
            f = root(1-16*y*y, 2*r+5)
            actual = u*root(1-16*b*b, 2*r+5)-v*root(1-16*(b+step)**2, 2*r+5)
            extra = 8*u*v*(step*step//power)*inv*pow(f, -3, period)
            assert (delta*f+extra-actual) % period == 0
            errors += (delta*f-actual) % period != 0
            tests += 1
    assert errors
    print("Pair translations and dropped correction errors", tests, errors)


def mesh_checks():
    tests = halfway = 0
    for r in (6, 7, 8):
        d = 1 << r
        bound = 1 << (r+3)
        period = 16*d*d
        length = bound//(2*d)
        slopes = [-(b+d//2)*pow(root(1-16*b*b, 2*r+5), -1, d) % d for b in range(d)]
        assert sorted(slopes) == list(range(d))
        total = 0
        for shift in range(1, length):
            area = 0
            for slope in slopes:
                offset = 16*d*(slope*shift % d)
                area += max(0, 2*bound-min(offset, period-offset))
            weight = 1+(shift == length//2)
            assert area*period == d*(2*bound)**2*weight
            total += 2*(length-shift)*weight
            halfway += weight == 2
            tests += 1
        assert total == length**2
    print("Equal-rank mesh shifts, doubled halfway", tests, halfway)


def clip_checks():
    pairs = missed = 0
    for r in (6, 7):
        d = 1 << r
        bound = 8*d
        period = 16*d*d
        c = 16*d
        for i, j in product(range(8), repeat=2):
            if i == j:
                continue
            k, h = 1+3*i, 1+3*j
            common = gcd(k, h)
            u, v = h//common, k//common
            step = 2*c*(common & -common)
            for b, shift in product((-37, 1, 2, 18), (-1, 0, 1)):
                f = root(1-16*b*b, 2*r+5)
                other = root(1-16*(b+d*shift)**2, 2*r+5)
                delta = (u*f-v*other+period//2) % period-period//2
                width = max(0, min(u*bound, delta+v*bound)-max(-u*bound, delta-v*bound))
                count = 0
                for z in range(1, period//c, 2):
                    x = (f+c*z*k+bound) % period-bound
                    y = (other+c*z*h+bound) % period-bound
                    count += x < bound and y < bound
                assert not count or width
                assert abs(count*step*u*v-width*(common & -common)) <= step*u*v*(common & -common)
                missed += abs(delta) < (u+v)*bound and not count
                pairs += 1
    print("Joint clips, projected overlaps with empty mesh", pairs, missed)


def masks():
    for r in (6, 7):
        d = 1 << r
        bound = 8*d
        bits = 2*r+5
        starts = 1 << (r-1)
        total = singleton = odd = outside = 0
        for z in range(starts):
            factor = 5 << (r+5)
            h = factor*((1 if factor % 3 == 1 else 5)+6*z)
            rows = [Counter() for _ in range(d//2+1)]
            for x, b, i in shared(h, 8, bound, r, bits):
                assert (x*x+16*b*b-1-h*(1+3*i)) % (1 << bits) == 0
                low = min(b % d, -b % d)
                rows[low][i] += 1
            for mask, side in product((1, 2, 4, 7), (0, 1)):
                for row in rows[1:-1]:
                    size = sum(count for i, count in row.items() if (mask & i).bit_count() % 2 == side)
                    total += size
                    singleton += size == 1
                    odd += size % 2
                    outside += size*(size-1)
        assert odd >= singleton >= total-outside
        print("Toy r, starts, selected hits, singletons, odd rows, ordered pairs",
              r, starts, total, singleton, odd, outside)


def physical():
    for gap in range(25):
        r = 110730952+gap
        bits = 2*r+1
        assert bits < 2**28 and 3*bits >= 4*166096418
        assert bits-10000 > 220000000
        assert 2*r+4-112000000+1 < r
        assert 2*166096418-5-2*r >= r-98
    lower = Fraction(1, 8)*(1-Fraction(1, 2**200))-Fraction(1, 32)*(1+Fraction(1, 2**200))
    assert lower > Fraction(9374, 100000)
    print("Physical widths, singleton floor above", 25, float(Fraction(9374, 100000)))


if __name__ == "__main__":
    transform_checks()
    expansion_checks()
    translation_checks()
    mesh_checks()
    clip_checks()
    masks()
    physical()
