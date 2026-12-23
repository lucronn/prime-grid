"""Finite-section lift, collision incidence, and binary orbit controls."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt


def f(x):
    return 2*x*x+x


def g(z):
    return 9*z*z-2*z


def clipped(poly, limit):
    radius = isqrt(limit)+1
    return [poly(x) for x in range(-radius, radius+1) if poly(x) < limit]


def parity_list(indices):
    odd = set()
    for index in indices:
        odd.symmetric_difference_update((index,))
    return odd


def section_replies():
    stats = Counter()
    for period, n in ((5, 4), (25, 4), (11, 8), (11*13, 8)):
        a, p = 2, 5
        h = a*p
        for c in (0, 3):
            base = 11+a*c
            assert gcd(72*base+17, p) == 1
            clip = 2*(base+h*period)
            xs, zs = clipped(f, clip), clipped(g, clip)
            levels = Counter(x+z for x, z in product(xs, zs))
            for scale in (a, h):
                # Fold each unary independently, then contract matching residues.
                size = h*period//scale
                coeff = Counter()
                for residue in range(scale):
                    left = parity_list(x//scale for x in xs if x % scale == residue)
                    right = parity_list((z+residue-base)//scale for z in zs
                                        if (z+residue-base) % scale == 0)
                    coeff.update(i+j for i, j in product(left, right))
                support = [i for i, value in coeff.items() if value % 2]
                stats["negative"] += sum(i < 0 for i in support)
                folded = parity_list(i % (8*size) for i in support)
                short = parity_list(i % size for i in support)
                starts = range(period) if period < 12 else (0, 1, period-1)
                slopes = range(period) if period < 12 else (0, 1, 5, 11, 13, period-1)
                for v, w in product(starts, slopes):
                    stats["draws"] += 1
                    stats["nonunit"] += 0 < w and gcd(w, period) > 1
                    stats["zero"] += w == 0
                    linear = [v+i*w for i in range(n)]
                    exact = [levels[base+h*(t % period)] % 2 for t in linear]
                    wrapped = [h//scale*(t % period) for t in linear]
                    raw = [h//scale*t for t in linear]
                    for mask in range(n):
                        active = [i for i in range(n) if i & mask == mask]
                        want = sum(exact[i] for i in active) % 2
                        got = sum(wrapped[i] in folded for i in active) % 2
                        wrong = sum(wrapped[i] in short for i in active) % 2
                        lifted = sum(raw[i] % (8*size) in folded for i in active) % 2
                        assert want == got
                        stats["replies"] += 1
                        stats["short errors"] += wrong != want
                        stats["wrap errors"] += lifted != want
    assert all(stats.values())
    print("lift checks", dict(stats))


def incidence():
    total = mismatches = good = 0
    a, h = 4, 5
    modulus = h**4
    scale = a*h
    positions = list(product(range(-3, 3), repeat=2))
    seen = Counter()
    for x, z in product(range(scale), repeat=2):
        if (f(x)+g(z)-11) % a:
            continue
        values = [((f(x+scale*t)-f(x)+g(z+scale*u)-g(z))//scale) % modulus
                  for t, u in positions]
        total += 1
        for i, j in combinations(range(len(values)), 2):
            if values[i] == values[j]:
                seen[i, j] += 1
        good += len(set(values)) == len(values)
    assert total == scale*h and max(seen.values()) <= scale
    assert 0 < good < total
    # Each fixed pair of unequal rank indices has exactly one colliding slope.
    for t, u in product((0, 1, 3, 61, 569), repeat=2):
        for i, j in combinations(range(4), 2):
            hits = sum((t-u+(i-j)*w) % modulus == 0 for w in range(modulus))
            assert hits == 1
            mismatches += hits
    print("classes, clean, worst incidence, slope equations",
          total, good, max(seen.values()), mismatches)


def remainder(poly, divisor):
    while poly.bit_length() >= divisor.bit_length():
        poly ^= divisor << (poly.bit_length()-divisor.bit_length())
    return poly


def poly_gcd(left, right):
    while right:
        left, right = right, remainder(left, right)
    return left


def cyclotomic():
    tests = 0
    for h, k in ((5, 3), (7, 2), (11, 2)):
        low = h**(k-1)
        cyclo = sum(1 << (i*low) for i in range(h))
        exponents = [i+low*((i*i+1) % h) for i in range(7)]
        assert len(set(e % low for e in exponents)) == 7
        for mask in range(1, 128):
            poly = sum(1 << e for i, e in enumerate(exponents) if mask >> i & 1)
            assert poly_gcd(poly, cyclo) == 1
            tests += 1
        assert poly_gcd(cyclo, (1 << h**k)+1) == cyclo
    print("primitive nonzero products", tests)


def scalar_controls():
    # Phi_25 is irreducible over F2, and Frobenius doubles the exponents.
    cyclo = sum(1 << (5*i) for i in range(5))
    traces = []
    for j in range(25):
        trace = 0
        for power in range(20):
            trace ^= 1 << ((j*2**power) % 25)
        traces.append(remainder(trace, cyclo))
    assert all(traces[j] == int(j > 0 and j % 5 == 0) for j in range(25))
    total = singular = 0
    for h in (5, 7, 11):
        scale = 4*h
        for x, z in product(range(h), repeat=2):
            if (72*(f(x)+g(z))+17) % h == 0:
                continue
            horizontal, vertical = (4*x+1) % h, (18*z-2) % h
            assert horizontal or vertical
            singular += not horizontal or not vertical
            for q in (h, h*h, h**3):
                for poly, start, unit in ((f, x, horizontal), (g, z, vertical)):
                    image = {((poly(start+scale*j)-poly(start))//scale) % q
                             for j in range(q)}
                    assert (len(image) == q) == bool(unit)
                    total += 1
    width = Fraction(1, 2**35)
    excess = ((Fraction(1, 12)+width)/2**64 + width/3
              +2*width*width+Fraction(9, 2**40))
    assert excess < Fraction(1, 2**32)
    t = 2**64
    x_min = (t+11)//12
    x_max = (t*2**35+12*t-1)//(12*2**35)
    z_max = t//2**20-1
    assert f(x_min) > t*t//72+t//16
    assert f(x_max)+g(z_max) < t*t//72+t*t//2**32
    assert t//2**35 > 4*11**4
    print("zero traces, direction maps, singular cases", traces.count(0), total, singular)


def cyclic_rank(poly, length):
    basis = {}
    for _ in range(length):
        row = poly
        while row and row.bit_length() in basis:
            row ^= basis[row.bit_length()]
        if row:
            basis[row.bit_length()] = row
        poly = ((poly << 1) & ((1 << length)-1)) | (poly >> (length-1))
    return len(basis)


def orbit_checks():
    checks = repeats = 0
    for odd, depth in ((3, 2), (7, 3), (15, 4), (31, 5)):
        # All irreducibles dividing z^odd+1 have degree dividing depth.
        factors = []
        for degree in range(1, depth+1):
            if depth % degree:
                continue
            for poly in range((1 << degree)+1, 1 << (degree+1), 2):
                if not remainder((1 << odd)+1, poly) and all(remainder(poly, q) for q in factors):
                    factors.append(poly)
        assert sum(q.bit_length()-1 for q in factors) == odd
        for lift in (1, 2, 4):
            length = lift*odd
            for pattern in (1, 3, 7, 11, 21, 37, 49, 63, 83, 177, 219):
                poly = remainder(pattern, (1 << length)+1)
                if not poly:
                    continue
                rank = cyclic_rank(poly, length)
                common = poly_gcd(poly, (1 << length)+1)
                assert rank == length-common.bit_length()+1
                active = 0
                for factor in factors:
                    full = sum(1 << (lift*i) for i in range(factor.bit_length())
                               if factor >> i & 1)
                    active += bool(remainder(poly, full))
                    repeats += not remainder(poly, factor) and bool(remainder(poly, full))
                assert length <= rank*poly.bit_count()
                assert rank <= active*depth*lift
                checks += 1
    assert repeats
    print("cyclic ranks, surviving repeated factors", checks, repeats)


def physical():
    h = 33554393
    assert all(h % i for i in range(2, isqrt(h)+1))
    assert 2**24 < h < 2**25
    residue = pow(2, h-1, h*h)
    assert residue != 1 and residue % h == 1
    r, a, p_low, p_high = 166096404, 110730963, 48397931, 49000000
    low = 221461813-151846106-25
    lifts = r-a-p_low+2
    bad_c = 4*lifts+4-p_low
    bad_w = 4*lifts+48-low
    assert low-lifts > p_high
    assert 2*r-a-221461813 == 32
    assert bad_c < -20000000 and bad_w < -40000000
    assert r-a-p_high > 6300000
    assert r-35-a-p_high-6300000 > 65000
    assert 320*10**9*8*31557600 < 2**67
    print("h square residue, low bits, lift bits, incidence logs",
          residue, low, lifts, bad_c, bad_w)
    m_low = 221461813-p_high
    for bits in (a, 80000000):
        terms = 2*(r-bits)+24
        orbits = m_low-1-terms-28
        assert orbits > 67
        print("retained dyadic bits, term log, orbit log", bits, terms, orbits)


if __name__ == "__main__":
    physical()
    section_replies()
    incidence()
    cyclotomic()
    scalar_controls()
    orbit_checks()
