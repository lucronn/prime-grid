"""Classify exchanges at the minimum size permitted by the given power sums."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod

from flint import fmpz, fmpz_poly

from prime_thirteen_directions import STEP, windows
from prime_thirteen_moments import prime, sums
from prime_thirteen_norm import distances, norm, pairs, triples
from structure import primes_through


LIMIT = 536_838_144 // (12 * STEP)
ROWS = range(13)


def shapes(size):
    """Translate to zero and keep one orientation of each subset."""
    for tail in combinations(range(1, 13), size - 1):
        rows = (0, *tail)
        if rows <= tuple(rows[-1] - r for r in reversed(rows)):
            yield rows


def split_shifts(rows, p):
    """Count roots, including multiplicities, for each F(X) - F(x) modulo p."""
    degree = len(rows)
    counts = [0] * p
    for x in range(p):
        # Expand F(x + T) one linear factor at a time. For most x the
        # coefficient of T is already nonzero.
        value, slope = 1, 0
        for a in rows:
            slope = (slope * (x - a) + value) % p
            value = value * (x - a) % p
        counts[value] += 1
        if not slope:
            coeff = [1]
            for a in rows:
                coeff.append(0)
                for j in range(len(coeff) - 1, 0, -1):
                    coeff[j] = (coeff[j] * (x - a) + coeff[j-1]) % p
                coeff[0] = coeff[0] * (x - a) % p
            assert coeff[0] == value and coeff[1] == 0
            counts[value] += next(i for i in range(2, degree+1) if coeff[i]) - 1
    assert counts[0] == degree and max(counts) == degree
    return {i for i in range(1, p) if counts[i] == degree}


def gap_limit(rows):
    """Bound 4 |F| in each inter-root gap, then require both gaps of the same sign."""
    caps = []
    for lo, hi in zip(rows, rows[1:]):
        other = [max(abs(a-lo), abs(a-hi)) for a in rows if a not in (lo, hi)]
        caps.append((hi-lo)**2 * prod(other))
    return max(min(caps[::2]), min(caps[1::2]))


def five():
    # The denominator divides the step and is coprime to 2, 3, 5, 7 and 13.
    limit = 536_838_144 // (12 * 2730)
    assert limit == 16387 and 11 * LIMIT <= limit
    certificate = []
    for rows in shapes(5):
        bound = gap_limit(rows)
        forced = tuple(p for p in primes_through(373) if not split_shifts(rows, p))
        ratio = Fraction(4 * prod(forced), bound * limit**6)
        certificate.append((ratio, rows, bound, forced))
    ratio, rows, bound, forced = min(certificate)
    print("Five: shapes, denominator cap, least ratio, rows, cap, product, primes",
          len(certificate), limit, float(ratio), rows, bound, prod(forced), forced)
    assert len(certificate) == 255 and ratio > 1


def sixth_denominators():
    """Map each possible L > 1 to its largest exact prime power q."""
    divisors = {}
    for m in range(1, LIMIT+1):
        powers = {1: 1}
        for p, e in fmpz(STEP*m).factor():
            p = int(p)
            if p % 6 != 1:
                continue
            powers = {d * p**k: max(q, p**k) for d, q in powers.items()
                      for k in range(e+1)}
        del powers[1]
        divisors.update(powers)
    return sorted(divisors.items())


def integral(rows):
    radius = isqrt(sum(a*a for a in rows))
    values = Counter(prod(x-a for a in rows) for x in range(-radius, radius+1) if x not in rows)
    return max(values.values())


def pair_coefficients(rows, den, total):
    # F((s+t)/2) = F((s-t)/2), expand in powers of t and cancel 2t.
    coeff = [1]
    for a in rows:
        term = total - 2*den*a
        coeff.append(0)
        for k in range(len(coeff)-1, 0, -1):
            coeff[k] += coeff[k-1]*term
    return coeff[1], coeff[3], coeff[5]


def asymmetric(rows, denominators, counts):
    total = sum(rows)
    variance = 6*sum(a*a for a in rows) - total**2
    bound = 2 * variance
    for den, q in denominators:
        if q**6 > bound * den**2:
            continue
        counts["cases"] += 1
        for deviation in range(q**3, isqrt(bound * den**2)+1, q**3):
            pair_sum, rem = divmod(deviation + den*total, 3)
            if rem:
                continue
            counts["sums"] += 1
            a, b, c = pair_coefficients(rows, den, pair_sum)
            assert a == 2*deviation
            disc = b*b - 4*a*c
            if disc < 0 or isqrt(disc)**2 != disc:
                continue
            counts["square discriminant"] += 1
            for num in {-b+isqrt(disc), -b-isqrt(disc)}:
                square, rem = divmod(num, 2*a)
                if rem or square <= 0 or isqrt(square)**2 != square:
                    continue
                t = isqrt(square)
                if (pair_sum-t) % 2:
                    continue
                u, v = (pair_sum+t)//2, (pair_sum-t)//2
                assert prod(u-den*x for x in rows) == prod(v-den*x for x in rows)
                counts["integer pairs"] += 1
                print("Pair before denominator check", rows, den, u, v, gcd(den, u), gcd(den, v))
                if gcd(u, den) != 1 or gcd(v, den) != 1:
                    continue
                counts["primitive pairs"] += 1
                x = fmpz_poly([0, 1])
                poly = prod(x-den*a for a in rows)
                _, factors = (poly-poly(u)).factor()
                print("Factors", factors)
                assert any(f.degree() > 1 for f, _ in factors)


def heron(radii):
    a, b, c = radii
    return (a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c)


def symmetric(rows, denominators, counts):
    old = tuple(2*x-rows[-1] for x in rows[3:])
    area = heron(old)
    if not area:
        assert old[0]+old[1] == old[2]
        assert all(x % 2 == 0 for x in old)
        counts["norm family"] += 1
        return
    counts["other triples"] += 1
    square = sum(x*x for x in old)
    assert area == square**2 - 2*sum(x**4 for x in old)
    for den, q in denominators:
        square_sum = square * den**2
        for s in range(q**4, isqrt(3*square_sum)+1, q**4):
            counts["large factors"] += 1
            # Choose the signs to make this factor the positive signed sum.
            quot, rem = divmod(area * den**4, s)
            if rem or (s*s-square_sum) % 2:
                continue
            e2 = (s*s - square_sum)//2
            e3, rem = divmod(-s**3 + 4*s*e2 - quot, 8)
            if rem:
                continue
            counts["integral cubics"] += 1
            # For three integral roots the discriminant must be a square.
            disc = s*s*e2*e2 - 4*e2**3 - 4*s**3*e3 - 27*e3**2 + 18*s*e2*e3
            assert disc < 0 or isqrt(disc)**2 != disc, (rows, den, s)


def six():
    denominators = sixth_denominators()
    print("Steps, nonunit denominators, largest", LIMIT, len(denominators), denominators[-1])
    asym, sym = Counter(), Counter()
    integers = Counter()
    for rows in shapes(6):
        integers[integral(rows)] += 1
        if rows == tuple(rows[-1]-a for a in reversed(rows)):
            sym["shapes"] += 1
            symmetric(rows, denominators, sym)
        else:
            asym["shapes"] += 1
            asymmetric(rows, denominators, asym)
    print("Integral maximum bucket histogram", sorted(integers.items()))
    print("Asymmetric", dict(asym))
    print("Symmetric", dict(sym))
    assert max(integers) < 6 and integers.total() == 416
    assert sym["norm family"] == 6 and sym["shapes"] == 40 and asym["shapes"] == 376


def replay():
    """Include every norm representation, even when it inserts a multiple of 7."""
    hits = []
    tested = Counter()
    catalog = list(windows())
    assert len(catalog) == len(set(catalog)) == 596
    for first, step in catalog:
        assert step % STEP == 0 and 1 <= step//STEP <= LIMIT
        line = {first+i*step for i in ROWS}
        assert all(map(prime, line))
        for old in triples(step):
            edge = old[-1]//step
            for new in distances(norm(*old[:2])):
                if old == new:
                    continue
                for r in range(edge, 13-edge):
                    pivot = first + r*step
                    removed, inserted = pairs(pivot, old), pairs(pivot, new)
                    assert removed <= line and inserted.isdisjoint(line)
                    tested["trials"] += 1
                    tested["multiple of seven"] += any(x % 7 == 0 for x in inserted)
                    if not all(map(prime, inserted)):
                        continue
                    changed = (line - removed) | inserted
                    assert len(changed) == 13 and sums(line) == sums(changed)
                    assert sums(line, 6)[-1] != sums(changed, 6)[-1]
                    hits.append((first, step, r, old, new, tuple(sorted(inserted))))
    print("Prime substitutions", dict(tested), len(hits), len({x[:2] for x in hits}),
          len({x[-1] for x in hits}))
    print("Start, step, one-based pivot, old/new distances in common units")
    for first, step, r, old, new, _ in sorted(hits):
        unit = gcd(*old, *new)
        print(first, step, r+1, unit, tuple(x//unit for x in old), tuple(x//unit for x in new))
    assert len(hits) == len({x[:2] for x in hits}) == 21 and len({x[-1] for x in hits}) == 20
    assert any(x[:3] == (17_746_277, 6_726_720, 9) for x in hits)


def controls():
    # A five-term equality of powers 1 through 4 outside the normalized span.
    a = (-9, -5, -1, 7, 8)
    b = tuple(-x for x in a)
    assert sums(a, 4) == sums(b, 4) and sums(a) != sums(b)
    shift = prod(b[0]-x for x in a)
    assert shift and all(prod(t-x for x in a) == shift for t in b)
    for p in primes_through(373):
        if shift % p:
            assert shift % p in split_shifts(a, p)
    assert sums((b[0]+1, *b[1:]), 4) != sums(a, 4)
    assert heron((13, 26, 39)) == heron((6, 31, 37)) == 0
    assert heron((6, 31, 38)) != 0
    print("Known five and six exchanges and damaged controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    controls()
    five()
    six()
    replay()
