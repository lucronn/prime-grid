"""Exact spacing controls for two rotated sums on the original power."""

from collections import Counter
from itertools import combinations, product
from math import gcd, prod

from flint import fmpz, fmpz_poly


def powers(d, k, following):
    """Powers of three in the six terms of the normalized resultant."""
    bit = int(2*k >= d)
    shift = bit*(2*k+following)
    raw = (2*bit*d, k+bit*d, 2*k+bit*d, 2*k+following, 3*k+following, 4*k+2*following)
    return tuple(e-shift for e in raw)


def trace(d, coefficient):
    """Sum of d-th powers of the two roots of Z²+Z+coefficient."""
    value = -1
    index = 1
    while index < d:
        value = value*value-2*coefficient**index
        index *= 2
    assert index == d
    return value


def group_heights(d, k, following):
    """Coefficient sums of the six groups before cyclic reduction."""
    coefficient = -3**int(2*k >= d)
    first = trace(d, coefficient)
    second = trace(2*d, coefficient)
    counts = (1, first, 1, second, first, 1)
    return [c*3**e for c, e in zip(counts, powers(d, k, following), strict=True)]


def height(d, k, following):
    return sum(group_heights(d, k, following))


def exceptional_bounds():
    """Count possible simultaneous predecessors of two vertex monomials."""
    length = 1 << 23
    vertices = [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2)]
    anchors = {1: 5, 2: 5, 3: 2, 4: 5, 5: 2}
    for r in range(4, 13):
        d = 1 << r
        sizes = [1, d//2+1, 1, d+1, d//2+1, 1]
        for k, bit in ((0, 0), (0, 1), (d-1, 1)):
            constants = group_heights(d, k, bit)
            gaps = [((6*c).bit_length()+38)//39 for c in constants]
            assert all(1 <= h <= length and 1 << (39*(h-1)) <= 6*c < 1 << (39*h)
                       for c, h in zip(constants, gaps, strict=True))
            slots = [n*h for n, h in zip(sizes, gaps, strict=True)]
            count = 0
            for first, anchor in anchors.items():
                x, y = vertices[first]
                a, b = vertices[anchor]
                for second, (u, v) in enumerate(vertices):
                    if second == anchor:
                        continue
                    det = abs(x*(v-b) - y*(u-a))
                    assert 1 <= det <= 4
                    count += slots[first]*slots[second]*gcd(det, length)
            s0, s1, s2, s3, s4, s5 = slots
            assert count == ((s1+2*s2)*(2*s0+2*s1+2*s2+s3+s4)
                             + (s3+2*s5)*(2*s0+s1+2*s3+s4+2*s5)
                             + s4*(2*s0+s1+4*s2+s3+2*s4))
            assert count < length**2
            if r in (8, 10, 12):
                print("Exceptional", r, k, bit, gaps, count, count/length**2)


def resultant_test():
    count = 0
    for d in (2, 4, 8, 16):
        for k, following in product(range(d), range(2)):
            bit = int(2*k >= d)
            exponents = powers(d, k, following)
            for a, w, z in product((1, 2, 4, 8), repeat=3):
                p = fmpz_poly([1, 1, 3**bit*a])
                q = fmpz_poly([1]+[0]*(d-1)+[w*3**k]+[0]*(d-1)+[z*3**(2*k+following)])
                s = trace(d, 3**bit*a)
                t = trace(2*d, 3**bit*a)
                terms = (a**(2*d), w*a**d*s, w*w*a**d, z*t, w*z*s, z*z)
                total = sum(term*3**e for term, e in zip(terms, exponents, strict=True))
                assert p.resultant(q) == total*3**(bit*(2*k+following))
                count += 1
    print("Integer resultants", count)


def sparse_test():
    # Coefficients of each trace have alternating signs. When bit=1 all
    # nonconstant coefficients vanish modulo three. The six shifts in w,z
    # are distinct before specialization.
    tally = Counter()
    for r in range(1, 13):
        d = 1 << r
        for bit in (0, 1):
            polynomial = fmpz_poly([0, 3**bit])
            for degree in (d, 2*d):
                polynomial_trace = trace(degree, polynomial)
                coefficients = [int(c) for c in polynomial_trace]
                assert len(coefficients) == degree//2+1
                assert all(c*(-1)**j > 0 for j, c in enumerate(coefficients))
                assert sum(map(abs, coefficients)) == trace(degree, -3**bit)
                if bit:
                    assert coefficients[0] == 1 and all(c % 3 == 0 for c in coefficients[1:])
                tally["traces"] += 1
        for k, following in product(range(d), range(2)):
            exponents = powers(d, k, following)
            assert min(exponents) == 0
            indices = [i for i, e in enumerate(exponents) if e == 0]
            if k == 0 or (k == d-1 and following):
                assert len(indices) > 1
                tally["exceptions"] += 1
            else:
                assert indices == ([0] if 2*k < d else [3])
                tally["single"] += 1
    length = 1 << 23
    assert 121 < 1 << 39
    assert 9*3**16 < 1 << 39
    assert max(height(16, k, b) for k in (0, 8) for b in (0, 1)) < 1 << 39
    for r in (12, 13):
        d = 1 << r
        gap = (length+2*d+5)//(2*d+6)
        assert (9*3**(2*d) < (1 << (39*gap))) == (r == 12)
        print("Spacing, minimal rotation gap, bound bits", r, gap, (9*3**(2*d)).bit_length())
    for g in range(24):
        d = 8 << g
        assert 20+16*d < 5*39*(1 << g)
    print("Sparse and subfield checks", dict(tally))


def aligned_roots(base, n, tally):
    """Check the single-equation restrictions even when no prefix hits."""
    for bit, sign in product((0, 1), (1, -1)):
        coefficient = 3**bit * sign
        discriminant = (1 - 4*coefficient) % n
        if bit == 0:
            expected = sign == -1 and base % 5 == 0
        else:
            q = 11 if sign == 1 else 13
            expected = pow(n, (q-1)//2, q) == 1
        assert (pow(discriminant, (n-1)//2, n) == 1) == expected
        if expected:
            root = int(fmpz(discriminant).sqrtmod(n))
            denominator = pow(2*coefficient, -1, n)
            pair = [(-1 + direction*root)*denominator % n for direction in (-1, 1)]
            assert all((1 + t + coefficient*t*t) % n == 0 for t in pair)
            if bit:
                assert {pow(t, (n-1)//2, n) for t in pair} == {1, n-1}
            tally["aligned_root_pairs", bit, sign] += 1


def matches(base, length, n, w, prime, brute, tally):
    period = 2*length
    phases = [pow(base, i, n) for i in range(period)]
    indices = {phase: i for i, phase in enumerate(phases)}
    assert len(indices) == period
    prefix = 1
    x = 3
    bits = bin((n-1)//(2*w))[3:]
    events = []
    kind = "prime" if prime else "composite"
    tally[kind, "schedules"] += 1
    for index, bit in enumerate(map(int, bits)):
        prefix = 2*prefix+bit
        y = x*x*3**bit % n
        inverse = pow(y, -1, n)
        hits = []
        for i, u in enumerate(phases):
            j = indices.get((-1-u*x)*inverse % n)
            if j is not None:
                hits.append((i, j))
        if brute:
            assert hits == [(i, j) for i, u in enumerate(phases) for j, v in enumerate(phases)
                            if (1+u*x+v*y) % n == 0]
            tally["brute_steps"] += 1
        tally[kind, "steps"] += 1
        for i, j in hits:
            assert (1+phases[i]*pow(3, prefix//2, n)+phases[j]*pow(3, prefix, n)) % n == 0
            if prime:
                difference = (j-2*i) % period
                if difference in (0, length):
                    tally["aligned_prime_matches", bit, difference == length] += 1
                    if bit == 0:
                        assert difference == length and base % 5 == 0
                    else:
                        q = 11 if difference == 0 else 13
                        assert pow(n, (q-1)//2, q) == 1
                assert pow((phases[i]**2-4*3**bit*phases[j]) % n, (n-1)//2, n) in (0, 1)
            events.append((index, i, j))
            tally[kind, "hits"] += 1
        x = y
    counterexample = None
    for (i, u, v), (j, u2, v2) in combinations(events, 2):
        r = j-i
        if r == 0:
            assert base <= 121
            tally["duplicate_pairs"] += 1
        elif r <= 12:
            d = 1 << r
            k = int(bits[i:j], 2)
            following = int(bits[j])
            phase_divisor = gcd(length, v-2*u, u2-d*u, v2-2*d*u)
            limit = height(d, k, following)
            assert limit >= base**phase_divisor
            if k and (k < d-1 or not following):
                gap = (length+2*d+5)//(2*d+6)
                assert limit >= base**gap
            tally["spaced_pairs"] += 1
            if r <= 3 and counterexample is None:
                counterexample = (base, length, w, i, j, (u, v), (u2, v2))
    return counterexample


def panels():
    small = [q for q in range(3, 258, 2) if fmpz(q).is_prime()]
    for length in (4, 8):
        tally = Counter()
        counterexample = None
        for base in range(2, 2001, 2):
            if base % 3 == 0:
                continue
            n = base**length+1
            if any(n > q and n % q == 0 for q in small):
                continue
            prime = bool(fmpz(n).is_prime())
            kind = "prime" if prime else "composite"
            if tally[kind] == 32:
                continue
            tally[kind] += 1
            if prime:
                aligned_roots(base, n, tally)
            odd_radical = prod(int(q) for q, _ in fmpz(base).factor() if q != 2)
            for w in sorted({1, odd_radical}):
                event = matches(base, length, n, w, prime, tally[kind] <= 4, tally)
                counterexample = counterexample or event
            if tally["prime"] == tally["composite"] == 32:
                break
        assert tally["prime"] == tally["composite"] == 32
        print("L, last B, tally, short pair", length, base, dict(tally), counterexample)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    resultant_test()
    sparse_test()
    exceptional_bounds()
    panels()
