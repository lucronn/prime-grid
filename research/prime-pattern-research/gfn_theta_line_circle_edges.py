"""Signed adjacent jumps, real norm collisions and projected wheel sizes."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, compress
from math import gcd, isqrt, prod
import sys


def chi8(n):
    return (0, 1, 0, -1, 0, -1, 0, 1)[n % 8]


def triangular(k):
    return k*(k+1)//2


def prefix(q):
    return (isqrt(8*q+1)+1)//2 if q >= 0 else 0


def m_bounds(h):
    first = isqrt(h)
    first += first*(first+1) < h
    return first, (isqrt(8*h+9)-3)//2


def axis_m(h):
    first, last = m_bounds(h)
    points = []
    for m in range(first, last+1):
        q = m*(m+1)-h
        count = prefix(q)
        if count != prefix(q-1):
            points.append((m, count-1))
    return points


def axis_k(h):
    points = []
    for k in range((isqrt(8*h+9)-5)//2+1):
        target = h+triangular(k)
        if target % 2:
            continue
        q = target//2
        if prefix(q) != prefix(q-1):
            points.append((prefix(q)-1, k))
    return points


def literal(targets):
    rows = defaultdict(list)
    for m in range(1, isqrt(2*max(targets))+1):
        for k in range(m):
            h = m*(m+1)-triangular(k)
            if h in targets:
                rows[h].append((m, k))
    return rows


def gaussian(n):
    return sum((-1)**b for b in range(1, isqrt(n//16)+1)
               if isqrt(n-16*b*b)**2 == n-16*b*b)


def compare_rows():
    total = edge = wrong_sign = without_zero = repeated = 0
    for low, high in ((2, 1024), (1024, 4096)):
        targets = set(range(low, high, 2))
        rows = literal(targets)
        for h in targets:
            points = rows[h]
            assert points == axis_m(h) == axis_k(h)
            total += 1
            edge += any(k == m-1 for m, k in points)
            without_zero += any(k == 0 for m, k in points)
            n = 8*h+1
            if isqrt(n)**2 == n:
                continue
            signed = sum((-1)**m for m, _ in points)
            assert signed == gaussian(n)
            wrong_sign += signed != len(points)
            repeated += n % 9 == 0 and len(points) > 0
    assert edge and wrong_sign and without_zero and repeated
    print("Exact rows, dropped upper edge, unsigned errors, dropped zero, 9-multiples",
          total, edge, wrong_sign, without_zero, repeated)


def collision_checks():
    same_m = same_k = wrong = repeated_args = 0
    for H in range(16, 1601, 48):
        rows = defaultdict(list)
        args = defaultdict(list)
        for a in range(1, 23, 3):
            h = H*a//8
            for point in axis_m(h):
                rows[a].append(point)
            first, last = m_bounds(h)
            for m in range(first, last+1):
                q = m*(m+1)-h
                assert q % 2 == 0
                args[q].append((a, m))
        for choices in args.values():
            for (a, m), (b, u) in combinations(choices, 2):
                assert (m-u)*(m+u+1) == H*(a-b)//8
                repeated_args += 1
        for b, a in combinations(sorted(rows), 2):
            d, s = a-b, a+b
            for m, k in rows[a]:
                for u, j in rows[b]:
                    if k == j:
                        e, o = sorted((m-u, m+u+1), key=lambda x: x % 2)
                        assert 8*e*o == H*d
                        y = 2*k+1
                        assert 2*(d*o-s*e)**2-(d*y)**2 == 8*a*b*e*e+d*d
                        wrong += 2*(d*o+s*e)**2-(d*y)**2 != 8*a*b*e*e+d*d
                        same_k += 1
                    if m == u:
                        e, o = sorted((j-k, j+k+1), key=lambda x: x % 2)
                        assert 4*e*o == H*d
                        x = 2*m+1
                        assert (d*o+s*e)**2-2*(d*x)**2 == 4*a*b*e*e-d*d
                        wrong += (d*o-s*e)**2-2*(d*x)**2 != 4*a*b*e*e-d*d
                        same_m += 1
    assert same_m and same_k and wrong and repeated_args
    print("Equal m, equal k, wrong completed signs, shared q", same_m, same_k, wrong, repeated_args)


def primes_through(limit):
    flags = bytearray([1])*((limit+1)//2)
    flags[0] = 0
    for p in range(3, isqrt(limit)+1, 2):
        if flags[p//2]:
            start = p*p//2
            flags[start::p] = bytes(1+(len(flags)-1-start)//p)
    return compress(range(1, limit+1, 2), flags)


def local_checks():
    failures = count = 0
    for p in primes_through(251):
        if p == 3:
            continue
        conic = [(x, y) for x in range(p) for y in range(p)
                 if (2*x*x-y*y-1) % p == 0]
        assert len(conic) == p-chi8(p)
        assert len({x for x, _ in conic}) == (p+1)//2
        y_count = len({y for _, y in conic})
        assert y_count == (p+1+(2-p % 4)-chi8(p))//2
        failures += y_count != (p+1)//2
        count += 1
    assert failures
    print("Projected primes and unequal axis counts", count, failures)


def projected_scans():
    checked = matches = rows = 0
    for wheel in (5, 7, 11):
        primes = [p for p in primes_through(wheel) if p > 3]
        P = prod(primes)
        m_keys = [m for m in range(P) if all(
            pow(2*(2*m+1)**2-1, (p-1)//2, p) != p-1 for p in primes)]
        k_keys = [k for k in range(4*P) if k % 4 in (0, 3) and all(
            pow(2*((2*k+1)**2+1), (p-1)//2, p) != p-1 for p in primes)]
        assert len(m_keys) == prod((p+1)//2 for p in primes)
        assert len(k_keys) == 2*prod((p+1+(2-p % 4)-chi8(p))//2 for p in primes)
        for shift in (4, 7):
            factor = P << shift
            H = factor*(1 if factor % 3 == 1 else 5)
            for a in range(1, wheel+1, 3):
                h = H*a//8
                first, last = m_bounds(h)
                points = axis_m(h)
                for keys, step, lo, hi, coord in ((m_keys, P, first, last, 0),
                                                  (k_keys, 4*P, 0, last-1, 1)):
                    direct = {i for i in range(lo, hi+1) if i % step in keys}
                    merged = {i for key in keys for i in range(lo+(key-lo) % step, hi+1, step)}
                    assert merged == direct and all(p[coord] in merged for p in points)
                    assert abs(len(merged)*step-len(keys)*(hi+1-lo)) < step*len(keys)
                    checked += len(merged)
                    matches += len(points)
                    rows += 1
    print("Projected rows, inputs, hits", rows, checked, matches)


def progressions():
    tests = congruences = skipped = bad = 0
    for wheel, shift, starts in ((5, 4, 35), (7, 5, 17), (11, 6, 9)):
        P = prod(p for p in primes_through(wheel) if p > 3)
        F = P << shift
        w = 1 if F % 3 == 1 else 5
        for a in range(1, wheel+1, 3):
            first, step = 1+F*w*a, 6*F*a
            norms = [first+step*j for j in range(starts)]
            brute = 0
            for n in norms:
                jumps = axis_m((n-1)//8)
                assert all(gcd(n, 6*P) == 1 and k % 4 in (0, 3) for m, k in jumps)
                ideals = sum(chi8(d) for d in range(1, isqrt(n)+1) if n % d == 0)
                assert len(jumps) == ideals
                brute += ideals
                tests += 1
            counted = 0
            unrestricted = Fraction()
            restricted = Fraction()
            for d in range(1, isqrt(norms[-1])+1):
                start = max(0, (d*d-first)//step+1)
                skipped += start != 0
                term = Fraction(chi8(d)*(starts-start), d)
                unrestricted += term
                if gcd(step, d) != 1:
                    continue
                assert gcd(6*P, d) == 1
                residue = -first*pow(step, -1, d) % d
                initial = start+(residue-start) % d
                hits = len(range(initial, starts, d))
                assert hits == sum(n % d == 0 and n > d*d for n in norms)
                assert abs(d*hits-(starts-start)) < d
                restricted += term
                counted += chi8(d)*hits
                congruences += 1
            assert counted == brute
            bad += unrestricted != restricted
    assert skipped and bad
    print("Rough rows, congruences, moving cutoffs, unrestricted errors", tests, congruences, skipped, bad)


def physical_wheel():
    unit = 1 << 160
    mprod = kprod = real = unit
    count = 0
    for p in primes_through(1 << 25):
        chi = chi8(p)
        real += (-chi*real)//p
        if p > 3:
            mprod += mprod//p
            kprod += (1+(2-p % 4)-chi)*kprod//p
            count += 1
    # An absolute 2^101 rounding allowance covers each scaled product.
    err = 1 << 101
    L = sum(Fraction(1, (2*j+1) << (j+1)) for j in range(100))
    low = L*real/unit
    high = (L+Fraction(1, 2**100))*(real+err)/unit
    print("Number of primes from five", count)
    for name, lower, upper in (("m normalized", Fraction(mprod, unit), Fraction(mprod+err, unit)),
                               ("k normalized", Fraction(kprod, unit), Fraction(kprod+err, unit)),
                               ("real mean", low, high),
                               ("panel mean", low*2**23, high*2**23)):
        scale = 10**10
        print(name, lower*scale//1, -((-upper*scale)//1), "units of 1e-10")


def physical_sizes():
    assert 34**16 < 2*33**16
    rank_bits, shift, radius = 23, 112000000, 166096418
    even_bits = radius+1-(shift-3)
    norm_bits = 2*(radius+1)+54
    divisor_bits = (norm_bits+15)//16+5*(1 << 16)
    pairs = 2*rank_bits+even_bits+divisor_bits+32
    assert 171700000-pairs > 96000000
    assert 2*rank_bits+even_bits+1 < 54100000
    print("Even choices, norm, divisor and collision bits", even_bits, norm_bits, divisor_bits, pairs)
    n = 1 << rank_bits
    unit = 1 << 64
    sqrt2 = Fraction(isqrt(2*unit**2), unit)
    top = Fraction(isqrt((3*n+1)*unit**2), unit)
    integral = Fraction(2, 9)*((3*n+1)*top-1)
    error = Fraction(1, unit)
    upper2 = sqrt2+error
    lower = sqrt2*(integral-top-error)/(1 << 34)
    upper = upper2*(1+Fraction(1, 1 << 27))*(integral+1)/(1 << 34)
    mlo = (sqrt2-1)*lower-error
    mhi = (upper2-1)*upper+error
    klo = sqrt2*lower/2-error
    khi = upper2*upper/2+error
    # Relative uncertainty from the final progression fragments is below 2^-64.
    pmlo = mlo*Fraction(93815415090, 10**10)*(1-error)
    pmhi = mhi*Fraction(93815415091, 10**10)*(1+error)
    pklo = klo*Fraction(101742718401, 10**10)*(1-error)
    pkhi = khi*Fraction(101742718402, 10**10)*(1+error)
    for key, a, b in (("Raw m", mlo, mhi), ("Even-filtered k", klo, khi),
                      ("Projected m", pmlo, pmhi), ("Projected k", pklo, pkhi),
                      ("Ratio k/m", pklo/pmhi, pkhi/pmlo)):
        print(key, a*10**6//1, -((-b*10**6)//1), "units of 1e-6")


if __name__ == "__main__":
    compare_rows()
    collision_checks()
    local_checks()
    projected_scans()
    progressions()
    physical_sizes()
    if "--wheel" in sys.argv:
        physical_wheel()
