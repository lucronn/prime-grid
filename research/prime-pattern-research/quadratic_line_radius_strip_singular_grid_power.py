"""Repeated prime operators, integral masks and two primitive orientations."""

from collections import Counter
from math import comb, factorial, isqrt

from flint import fmpz, fmpz_poly

from quadratic_line_radius_strip_singular_grid_tower import reduce_set
from quadratic_line_radius_strip_singular_grid_weight import required
from quadratic_line_radius_strip_singular_hecke import divisor_mark


def ballot(e, h):
    return comb(e, h)-(comb(e, h-1) if h else 0)


def walks():
    counts = {0: 1}
    checks = 0
    for e in range(1, 65):
        next_counts = Counter()
        for level, count in counts.items():
            next_counts[level+1] += count
            if level:
                next_counts[level-1] += count
        counts = next_counts
        odd = []
        for h in range(e//2+1):
            assert counts[e-2*h] == ballot(e, h)
            if ballot(e, h) % 2:
                odd.append(h)
            checks += 1
        if e > 1 and e.bit_count() == 1:
            assert odd == [0, 1]
        if (e+1).bit_count() == 1:
            assert odd == [0]
    print("Ballot counts", checks)


def signed_seventh(limit):
    coefficients = [0]*(limit+1)
    for w in range(1, isqrt(24*limit+1)+1, 2):
        if w % 3:
            coefficients[(w*w-1)//24] = (-1)**((w+1)//6)
    return fmpz_poly(coefficients)**7


def terms(series, c):
    if c % 3 != 1:
        return []
    return [(w, (-1)**((w+1)//6)*int(series[(8*c-w*w-7)//24]))
            for w in range(1, isqrt(8*c-7)+1, 2) if w % 3]


def transformed_moments(levels, p):
    result = []
    for i in range(8):
        values = [sum(a*w**(2*i) for w, a in part) for part in levels]
        scale = p**(3+2*i)
        while len(values) > 1:
            values = [values[l+1]+(scale*values[l-1] if l else 0)
                      for l in range(len(values)-1)]
        result.append(values[0])
    return result


def mask(moments, R, residue):
    # Product of the linear factors in x=w^2, before denominator division.
    numerator = [1]
    for j in range(1, R):
        shift = 24*(j-residue)-1
        numerator = [a+shift*b for a, b in zip([0]+numerator, numerator+[0])]
    value = sum(a*b for a, b in zip(numerator, moments))
    quotient, rem = divmod(value, 24**(R-1)*factorial(R-1))
    assert not rem
    return quotient


def scalar(part, R, residue, scale):
    return sum(a*comb(((scale*w)**2-1)//24+R-1-residue, R-1) for w, a in part)


def signed_checks():
    cases = [(p, e, m) for m in (1, 7, 13) for p, e in ((5, 2), (5, 4), (17, 2), (41, 2))]
    cases.extend([(5, 6, 1), (7, 2, 1)])
    series = signed_seventh(max(m*p**e for p, e, m in cases)//3)
    stats = Counter()
    examples = {}
    for p, e, m in cases:
        levels = [terms(series, m*p**i) for i in range(e+1)]
        moments = transformed_moments(levels, p)
        for w, a in levels[e]:
            assert (a & 1) == divisor_mark(8*m*p**e-w*w)
        for R in (2, 4, 8):
            for residue in range(R):
                exact = mask(moments, R, residue)
                scaled = sum(ballot(e, h)*p**(3*h)*scalar(levels[e-2*h], R, residue, p**h)
                             for h in range(e//2+1))
                assert scaled == exact
                primitive = sum(a for w, a in levels[e] if w % p
                                and (w*w-1)//24 % R == residue) % 2
                if e == 6:
                    kind, guess = "nondyadic", exact % 2
                elif p == 7:
                    kind, guess = "exception", exact % 2
                else:
                    assert exact % 2 == primitive
                    wrong = scalar(levels[e], R, residue, 1)+scalar(levels[e-2], R, residue, 1)
                    kind, guess = "unscaled", wrong % 2
                    stats["valid cases"] += 1
                if guess != primitive:
                    stats[kind+" errors"] += 1
                    examples.setdefault(kind, (p, e, m, R, residue, guess, primitive))
                stats["signed checks"] += 1
    assert all(stats[k] for k in ("unscaled errors", "nondyadic errors", "exception errors"))
    print("Signed recurrence and masks", dict(stats))
    print("Counterexamples p, e, m, R, residue, guess, primitive", examples)


def lifted_root(function, bits):
    root = 1
    for i in range(1, bits):
        if function(root) % (2 << i):
            root += 1 << i
    assert function(root) % (1 << bits) == 0
    return root


def extreme(p, e, s):
    u, v = {41: (1, 3), 5: (1, -1)}[p]
    assert 2*u*u+u*v+4*v*v == p
    m = 2**(s-1)
    r = lifted_root(lambda t: t*t-t+8, s-1)
    z = lifted_root(lambda t: t**3-r, s-1)
    plus = z*(u+4*v*pow(r, -1, m)) % m
    minus = p*pow(plus, -1, m) % m
    result = set()
    units = pow(plus, e, m), pow(minus, e, m)
    b = pow(p, e, m)
    for direction, unit in zip((1, -1), units):
        if (1+direction*e) % 3 == 0:
            odd = z*unit % m
            trace = (odd+2*b*pow(odd, -1, m)) % m
            result.symmetric_difference_update([(8*b-trace*trace) % (2*m)])
    return result, units, b


def correction(p, e):
    targets = []
    A = 8*p**e
    for y in range(1, isqrt(A//31)+1, 2):
        x = isqrt(A-31*y*y)
        if x % p and x*x+31*y*y == A:
            targets.append(31*y*y)
    assert len(targets) == 1
    for s in range(4, 11):
        assert extreme(p, e, s)[0] == reduce_set(targets, s)
    return targets


def actual_rows():
    for p, e in ((41, 2), (41, 4), (5, 2), (5, 4), (5, 8)):
        targets = correction(p, e)
        stats = Counter()
        prior = set()
        for j in (0, 1):
            center = 8*p**e*31**(2*j)
            raw, primitive = set(), set()
            for w in range(1, isqrt(center-1)+1, 2):
                if w % 3 == 0:
                    continue
                n = center-w*w
                f = divisor_mark(n)
                stats["visits"] += 1
                if w % p == 0:
                    assert f == divisor_mark(n//(p*p))
                    stats["removed"] += 1
                    continue
                if f:
                    raw.symmetric_difference_update([n % 1024])
                    if j and w % 31:
                        primitive.symmetric_difference_update([n % 1024])
                        stats["prime" if fmpz(n).is_prime() else "extra"] += 1
            for s in range(4, 11):
                certified = e >= required(s) if p == 41 else s == 4 and e >= 4
                if certified:
                    assert not reduce_set(raw, s)
                    stats["certified raw"] += 1
                if j:
                    expected = reduce_set(targets, s, j)
                    exact = reduce_set(raw, s) ^ reduce_set(prior, s, 1) ^ expected
                    assert reduce_set(primitive, s) == exact
                    stats["correction-only misses"] += exact != expected
                    assert not certified or exact == expected
            prior = raw
        print("Prime, exponent, checks", p, e, dict(stats))


def symbolic():
    for p, e, s in ((41, 2**24, 16), (5, 2**26, 28), (5, 2**26, 29)):
        _, units, b = extreme(p, e, s)
        assert units == (1, 1) and b == 1 and e % 3 == 1
        if p == 41:
            assert required(s) == 11_205_288 < e
        print("Symbolic prime, power, depth, primitive units", p, e, s, units)


if __name__ == "__main__":
    walks()
    signed_checks()
    actual_rows()
    symbolic()
