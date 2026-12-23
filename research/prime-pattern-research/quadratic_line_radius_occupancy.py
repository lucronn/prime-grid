"""Reverse the low lattice into intervals of scaled dot products and multipliers."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt

from flint import arb, ctx

from quadratic_line_cartier import ideal_points
from quadratic_line_proth_fold import K_BITS, X_BITS
from quadratic_line_radius import H
from quadratic_line_radius_midpoint import low_words


def squarefree_part(n):
    scale = 1
    for p in range(2, isqrt(n)+1):
        while n % (p*p) == 0:
            n //= p*p
            scale *= p
    return n, scale


def ideal_norm(d, *elements):
    """Index of the sum of principal ideals in Z[sqrt(-d)] via 2 by 2 minors."""
    columns = []
    for a, b in elements:
        columns.extend(((a, b), (-d*b, a)))
    return gcd(*(a*y-b*x for (a, b), (x, y) in combinations(columns, 2)))


def separation(form, c, lt, points, stats):
    d, scale = squarefree_part(form)
    assert d % 8 == 1
    modulus = (0, 2*c*scale)
    q = 4*c*c*form
    assert ideal_norm(d, modulus) == q
    for (s1, u1), (s2, u2) in combinations(points, 2):
        assert s1 != s2 and (s1-s2) % (2*form) == 0 and (u1-u2) % (4*c*c) == 0
        v = c*s1, scale*lt*u1
        w = c*s2, scale*lt*u2
        m = ideal_norm(d, v)
        assert m == ideal_norm(d, w)
        common = ideal_norm(d, modulus, v)
        assert common == ideal_norm(d, modulus, w)
        shared = ideal_norm(d, v, w)
        assert shared % common == 0
        difference = ideal_norm(d, (v[0]-w[0], v[1]-w[1]))
        assert difference <= 4*m and difference % (q*(shared//common)) == 0
        stats["gcd pairs"] += 1
        stats["imprimitive"] += common > 1
        stats["raw gcd fails"] += difference % (q*shared) != 0


def progression(width, h, low, value):
    """Solve the affine norm lift and determinant exactly before imposing positivity."""
    a, b, inv, p, q = low
    form = 8*p*p+q*q
    origin = inv*((value-a*a-8*b*b)//(16*h)) % h
    slope = -(b+h//2)*inv % h
    first = 8*p*b-q*a-8*h*q*origin
    bound = width*isqrt(h)
    period = 8*h*h
    assert 4*bound == period
    r = 1-bound+(first+bound-1) % period
    assert -bound < r < 3*bound
    # p J - q H is fixed. Primitivity in the lattice gives a unit modulo |q|.
    delta = (r-first)//period
    coeff = (p-slope*q)//h
    assert gcd(coeff, q) == 1
    j = delta*pow(coeff, -1, abs(q)) % abs(q)
    shift = (coeff*j-delta)//q
    x = a+8*h*(origin+slope*j+h*shift)
    y = b+h*j
    assert 8*p*y-q*x == r and (x*x+8*y*y-value) % (16*h*h) == 0
    assert 2*(p*x+q*y) % h == 0
    residue = 2*(p*x+q*y)//h % (2*form)
    return r, residue


def root_intervals(lo, hi, c):
    if hi < 0:
        return
    high = isqrt(hi//(c*c))
    low = isqrt((lo-1)//(c*c))+1 if lo > 0 else 0
    yield low, high
    yield -high, -max(low, 1)


def inverse(width, h, c, low, lt, seeds, stats):
    a, b, _, p, q = low
    form = 8*p*p+q*q
    first, last = seeds[0], seeds[-1]
    a2 = (width-1)**2
    r, residue = progression(width, h, low, a2-width*(lt*first)**2)
    assert (r, residue) == progression(width, h, low, a2-width*(lt*last)**2)
    short = a2-width*(lt*(first+2*c*c))**2
    other = progression(width, h, low, short)
    assert (r != other[0]) == (q % 2 == 1)
    stats["short residue fails"] += r != other[0]
    stats["prefix lists"] += 1
    stats["nonunit direction"] += gcd(p, q) > 1
    m, rem = divmod(form*a2-r*r, width)
    assert rem == 0
    lo, hi = m-form*(lt*last)**2, m-form*(lt*first)**2
    hits = []
    visits = 0
    for lower, upper in root_intervals(lo, hi, c):
        start = lower+(residue-lower) % (2*form)
        for s in range(start, upper+1, 2*form):
            visits += 1
            square, remainder = divmod(m-(c*s)**2, form*lt*lt)
            if remainder or isqrt(square)**2 != square:
                continue
            u = isqrt(square)
            if u not in seeds:
                stats["wrong residue"] += 1
                continue
            dot = s*h//2
            x, rx = divmod(8*p*dot-q*r, form)
            y, ry = divmod(q*dot+p*r, form)
            assert not rx and not ry and (x-a) % (8*h) == (y-b) % h == 0
            assert x*x+8*y*y+width*(lt*u)**2 == a2
            if y <= 0:
                stats["wrong sign"] += 1
                continue
            hits.append((s, u))
            yield u, abs(x), y
    if hi >= 0 and hi-lo < 4*form*form*c*c:
        assert visits <= 2
    if len(hits) > 1:
        separation(form, c, lt, hits, stats)
    stats["dot visits"] += visits
    stats["max visits"] = max(stats["max visits"], visits)
    stats["empty"] += not hits


def controls():
    algebra = Counter()
    stats = Counter()
    for k in (3, 6, 9):
        h = 2**(4*k//3)
        width = 2*4**k
        c = h//2**k
        bases = list(low_words(width, h, algebra))
        period = 4*c*c
        for wheel, t in product((1, 7), (1, 3, 5, 7)):
            lt = wheel*t
            limit = isqrt(width-2)//lt
            groups = defaultdict(list)
            for u in range(1, limit+1, 2):
                if k == 9 and u % period > 7:
                    continue
                groups[u % period].append(u)
            for values in groups.values():
                for start in sorted({0, len(values)//2}):
                    seeds = range(values[start], values[-1]+1, period)
                    truth = []
                    for u in seeds:
                        value = (width-1)**2-width*(lt*u)**2
                        truth.extend((u, x, y) for x, y in ideal_points(value) if y % 2)
                    found = [point for low in bases
                             for point in inverse(width, h, c, low, lt, seeds, stats)]
                    assert sorted(found) == sorted(truth)
                    stats["intervals"] += 1
                    stats["multiple u"] += len(seeds) > 1
                    stats["labels"] += len(seeds)
                    stats["points"] += len(found)
    assert stats["short residue fails"] and stats["multiple u"] and stats["wrong sign"]
    print("Inverted prefix lists", dict(stats))
    planted = Counter()
    for u in range(1, 128, 2):
        # Two equal norms in one ideal coset, with both multipliers positive.
        separation(9, 2, 1, [(2*(u+8)+9, u), (2*(u+8)-9, u+16)], planted)
    assert planted["imprimitive"] and planted["raw gcd fails"]
    print("Planted ideal checks", dict(planted))


def bounds():
    h_bits = 4*K_BITS//3
    c_bits = h_bits-K_BITS
    hidden = K_BITS-H-36-2*c_bits-1
    assert X_BITS == h_bits+2*c_bits+1 and hidden == 26_927_249
    assert 139*2**20 < 2**28
    assert 2**20 < 2**21 and h_bits % 2 == 0
    ln2 = arb(2).log()
    log_q = 26*ln2
    first = 2*ln2*(2**10/ln2**2+2**26/log_q**2*(1+2/log_q/(1-3/(10*ln2))))
    rest = ((arb(3)/2)**26+36*(arb(4)/3)**26)/log_q
    assert 39**26 < 2*38**26
    assert first < 350_000 and rest < 6_000
    divisor = arb(h_bits+1)/26+first+rest
    assert X_BITS+h_bits+4 < 2**29-1
    assert divisor+29+3 < 4_620_000
    print("Divisor log bounds and reduced ideal cost", first.str(12), rest.str(12),
          (divisor+29+3).str(12))
    # The second bound is for the large reduced norm regime only.
    assert 2+2*(h_bits+1) < 2**28
    level = 13_463_560
    endpoint = arb(2)**(10+19+2*level-hidden)*(1+level*ln2)**2
    prime = arb("9.636613")/(arb(".3115")*(level-20)*ln2)+endpoint
    assert prime < arb(".00000332")
    debit = hidden-10-19-4_620_000-13
    print("Remaining bits, hit exponent with carries, fallback prime ceiling",
          hidden, debit, prime.str(12))
    assert debit == 22_307_207


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    with ctx.workprec(128):
        bounds()
