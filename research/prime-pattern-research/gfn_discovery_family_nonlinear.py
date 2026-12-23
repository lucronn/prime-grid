"""Exact local counts for nonlinear maps into homogeneous cyclotomic forms."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, gcd, isqrt, prod

from gfn_discovery_family_gap import (
    HEIGHT_BITS,
    polynomial,
    root_by_order,
    trial_count,
)

MAX_INPUT_DEGREE = 2**17


def tail(d, cutoff):
    assert 2 * cutoff > 3 * d
    return Fraction(1, 2 * cutoff - 3 * d)


def refined_checks():
    values = {1: {}, -1: {}}
    for m in range(1, 257):
        d = sum(gcd(i, m) == 1 for i in range(1, m + 1))
        for sign, prior in values.items():
            divisors = prod(v for j, v in prior.items() if m % j == 0)
            value, rem = divmod(2**m - sign**m, divisors)
            assert rem == 0
            prior[m] = value
            if m > 2:
                assert 32 * value >= 9 * 2**d
        if m <= 2:
            continue
        step = m if m % 2 == 0 else 2*m
        assert step >= 2*d and d % 2 == 0
        first = 1 + step * ((1024 + step - 1) // step)
        assert first - step <= 1024 < first
        total = sum(Fraction(d, q*(q - d)) for q in range(first, first + 32*step, step))
        assert total < tail(d, 1024)
    print("Signed primitive heights, progression sums", 2*254, 254)


def log_caps(bits, r):
    assert bits >= 32 and 1 <= r <= MAX_INPUT_DEGREE
    q = 2**bits
    h = HEIGHT_BITS
    d = h
    small = h // 15
    determinant = Fraction(4 * h + 3 * small, 2 * bits * (q - small))
    return {
        "affine": 3 * r * tail(d, q) + Fraction(h + 2 * d, bits * (q - d)),
        "affine_drop": 3 * r * tail(small, q) + determinant
        + Fraction(h + 2 * small, bits * (q - small)),
        "projective": (2 * r + 1) * tail(d, q),
        "projective_drop": (2 * r + 1) * tail(small, q) + determinant,
    }


def excess(z):
    assert 0 < z < Fraction(1, 101)
    return z / (1 - z)


def upper(x):
    places = 5
    while x * 10**places < 100_000:
        places += 1
    return f"{ceil(x * 10**places)}e-{places}"


def prices():
    width = 905_348_067_328 - 833_544_593_152
    assert 16 * 2**32 <= width < 17 * 2**32
    assert (905_348_067_328**4).bit_length() * 2**21 < HEIGHT_BITS
    assert 7 * 1_205_862_401 < 2**33 and 1_205_862_401 < 2**32
    for b in (32, 46, 81, 83):
        for r in (1, MAX_INPUT_DEGREE):
            caps = log_caps(b, r)
            affine = max(caps["affine"], caps["affine_drop"])
            projective = max(caps["projective"], caps["projective_drop"])
            jobs = trial_count(1 + excess(max(affine, projective)))
            print(b, r, "affine, projective, jobs", upper(excess(affine)),
                  upper(excess(projective)), jobs)
        print(b, "base strip, five factors",
              upper(excess(tail(2**23, 2**b))), upper(excess(4 * tail(2**21, 2**b))))


def direct(x, y, q, degree, third):
    if x % q == y % q == 0:
        return 0, 0
    return int(polynomial(x, y, degree, third) % q == 0), 1


def affine_cases(z):
    return (
        (1, (1, 0), (0, z)),
        (1, (0, 1), (z, 2*z)),
        (1, (1, 0), (3*z, z)),
        (1, (1, 0), (0, 5*z)),
        (2, (z*z + 1, z), (z, z*z - 1)),
        (3, (z + 2, z**3), (1, z - 1)),
        (2, (z*z, z + 1), (z + 1, z*z)),
    )


def affine_check(q, index, degree, third, nroots, counts):
    fibers = list(zip(*(affine_cases(z) for z in range(q)), strict=True))
    for case, family in enumerate(fibers):
        r, (x0, y0), (a0, c0) = family[1]
        det = x0*c0 - y0*a0
        assert det
        exceptional = root_by_order((a0, c0), q, index)
        hits = total = extra = added = bad = omitted = 0
        for _, (x, y), (a, c) in family:
            observed = [direct(x + t*a, y + t*c, q, degree, third) for t in range(q)]
            actual = tuple(map(sum, zip(*observed, strict=True)))
            vertical = direct(a, c, q, degree, third)
            if (x*c - y*a) % q:
                miss = int(root_by_order((a, c), q, index))
                omitted += miss
                expected = nroots - miss, q
                extended = nroots, q + 1
            else:
                bad += 1
                varying = bool(a % q or c % q)
                constant = bool(x % q or y % q)
                root = root_by_order((a, c) if varying else (x, y), q, index)
                live = q - 1 if varying else q * constant
                expected = live * root, live
                projective_live = q * (varying or constant)
                extended = projective_live * root, projective_live
            assert actual == expected
            assert (actual[0] + vertical[0], actual[1] + vertical[1]) == extended
            hits += actual[0]
            total += actual[1]
            extra += vertical[0]
            added += vertical[1]
        if det % q:
            assert bad <= 2*r and (exceptional or omitted <= r*nroots)
            assert hits*q*q >= total*(nroots*(q - 3*r) - q*exceptional)
            assert (hits + extra)*q*q >= (total + added)*nroots*(q - 2*r - 1)
            counts["slope_exception" if exceptional else "ordinary"] += 1
        else:
            counts["det_exception"] += 1
        if case == 0 and q == 5 and index == 4:
            assert (hits, total) == (8, 25)
            assert Fraction(total - hits, total) / Fraction(3, 5) == Fraction(17, 15)
        counts["fibers"] += q


DIAGONAL = ((1, 0, 0, 0), (0, 0, 0, 1))
COMPLEX = ((1, 0, 0, -1), (0, 1, 1, 0))
PENCILS = (
    DIAGONAL,
    COMPLEX,
    ((1, 0, 0, 0), (0, 1, 1, 0)),
    ((1, 0, 0, 0), (0, 1, 0, 0)),
    ((1, 0, 0, 0), (0, 0, 0, 5)),
    ((5, 0, 0, 0), (0, 0, 0, 5)),
    ((1, 0, 0, 1), (2, 1, 1, 3)),
)


def pencil_counts(pair, q, index, directions):
    a, b = pair
    zero_count = hits = roots = 0
    collapsed = False
    for x, y in directions:
        matrix = tuple((y*u - x*v) % q for u, v in zip(a, b, strict=True))
        p, r, s, t = matrix
        if not any(matrix):
            surplus = q + 1
            collapsed = True
        else:
            surplus = int((p*t - r*s) % q == 0)
        zero_count += surplus
        if root_by_order((x, y), q, index):
            roots += 1
            hits += q + 1 + q*surplus
    return hits - roots*zero_count, (q + 1)**2 - zero_count, collapsed, zero_count


def bilinear_check(q, index, degree, third, nroots, counts):
    directions = [(x, 1) for x in range(q)] + [(1, 0)]
    for pair in PENCILS:
        h, live, collapsed, zero_count = pencil_counts(pair, q, index, directions)
        hits = total = 0
        for (a, b), (c, d) in product(directions, repeat=2):
            x, y = (u*a*c + v*a*d + w*b*c + z*b*d for u, v, w, z in pair)
            struck, valid = direct(x, y, q, degree, third)
            hits += struck
            total += valid
        assert (hits, total) == (h, live)
        if collapsed:
            counts["collapsed" if live else "zero"] += 1
        else:
            assert zero_count in (0, 1, 2, q+1)
            assert h*((q+1)**2 - 2) >= live*nroots*(q-1)
            counts["every" if zero_count == q+1 else f"rank1_{zero_count}"] += 1
        if pair == DIAGONAL and q == 5 and index == 4:
            assert (hits, total) == (8, 34)
            assert Fraction(total - hits, total) / Fraction(3, 5) == Fraction(65, 51)
    if q > 13:
        return
    for pair in (DIAGONAL, COMPLEX):
        hits = total = estimated_hits = estimated_total = 0
        for e, f in directions:
            if pair == DIAGONAL:
                section = (e, 0, 0, 0), (0, 0, 0, f)
            else:
                section = (e, -f, -f, -e), (f, e, e, -f)
            h, live, _, _ = pencil_counts(section, q, index, directions)
            estimated_hits += h
            estimated_total += live
            for (a, b), (c, d) in product(directions, repeat=2):
                if pair == DIAGONAL:
                    x, y = a*c*e, b*d*f
                else:
                    u, v = a*c - b*d, a*d + b*c
                    x, y = u*e - v*f, u*f + v*e
                struck, valid = direct(x, y, q, degree, third)
                hits += struck
                total += valid
        assert (hits, total) == (estimated_hits, estimated_total)
        assert hits*q*q >= total*nroots*(q-5)
        counts["three_slots"] += 1


def check(exponents):
    counts = Counter()
    for i in exponents:
        degree = 2**i
        for third in (False, True):
            index = degree * (3 if third else 2)
            for q in range(2, 44):
                if index % q == 0 or any(q % p == 0 for p in range(2, isqrt(q) + 1)):
                    continue
                nroots = degree if (q - 1) % index == 0 else 0
                affine_check(q, index, degree, third, nroots, counts)
                bilinear_check(q, index, degree, third, nroots, counts)
                counts["fields"] += 1
    assert all(counts[k] for k in ("rank1_0", "rank1_1", "rank1_2", "every",
                                    "collapsed", "zero", "slope_exception", "det_exception"))
    print("Exponents", list(exponents), dict(counts))


if __name__ == "__main__":
    check(range(1, 3))
    check(range(3, 6))
    refined_checks()
    prices()
