"""Rule out a 20-product Pell input conversion. Python 3.10+, standard library.

Prior results used here (see gfn_family_four_sign_pell24_overlap.md):
* At sum(kappa) <= 2235 every row using <=3 signed-word forms lifts to Q.
  The target is proportional to kappa_i/(t-P_i). Call such a row cheap.
* A mark (i,p) with p not dividing kappa_i forces the row space to
  contain axis i. The two-forced-row census and exact outlier checks
  exclude four cheap rows with at least two forced rows. The separate
  two-term/forced-row intersection excludes a two-term row together with
  two other cheap rows if either of those other rows is forced.
* At most one row uses two products (gfn_family_four_sign_pell24_lift.md).

Here the other cases are checked with exact lattice points and necessary
normals on four coordinates. Any overlap of signed forms is allowed. The
product count charges each field tap even when the input form is shared.
The price additionally uses the existing first-fork lower bound for binary
preparation of the two shortest rows, separate from the output stage.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, lcm, prod


P = (2070, 2067, 2049, 2015, 2010)
T = (2105, 2102, 2097, 2090, 2084, 2081)
SLOTS = tuple(range(5))
FIELDS = tuple(range(6))
LIMIT = 2235
MARKS = (
    (),
    ((2, 53), (3, 29), (4, 23)),
    ((3, 41), (4, 29)),
    ((1, 23), (2, 41)),
    ((1, 17), (3, 23), (4, 37)),
    ((4, 71),),
)


def primitive(row):
    divisor = gcd(*row)
    return tuple(x//divisor for x in row)


def short_forms(size):
    # Every full-box word has l1 norm <=4. Divide out any common factor.
    for v in product(range(-3, 4), repeat=size):
        if v > (0,)*size and sum(map(abs, v)) <= 4 and gcd(*v) == 1:
            yield v


@cache
def planes(slots):
    """Two-dimensional spaces meeting the positive orthant, by boundary rays."""
    # Each coordinate radius is 2^18 P_i. The right side is floor(INT32_MAX/2^18).
    forms = [v for v in short_forms(len(slots))
             if sum(abs(x)*P[i] for x, i in zip(v, slots, strict=True)) <= 8191]
    unique = set()
    for a, b in combinations(forms, 2):
        pairs = tuple(zip(a, b, strict=True))
        if (0, 0) in pairs:
            continue
        rays = set()
        # Each boundary has at least one zero coordinate. Full support
        # ensures two distinct nonnegative rays span a positive cone.
        for x, y in pairs:
            ray = tuple(x*v-y*u for u, v in pairs)
            if not any(ray):
                continue
            if max(ray) <= 0:
                ray = tuple(-z for z in ray)
            if min(ray) >= 0:
                rays.add(primitive(ray))
        if len(rays) == 2:
            unique.add(tuple(sorted(rays)))
    return unique


@cache
def cones(f, slots):
    """Parametrize integer points after scaling both rays by the field gaps.

    For primitive U,V and g the gcd of their two-column minors, Cramer's
    rule puts every lattice point in the form (xU+yV)/g with x,y integral.
    Mod g all minors vanish and a Bezout combination of V equals 1, so
    U = -cV mod g for a unique c. Thus y=cx+gw and kappa=xA+wV.
    """
    gaps = [T[f]-P[i] for i in slots]
    result = []
    for rays in planes(slots):
        u, v = (primitive(tuple(x*d for x, d in zip(ray, gaps, strict=True))) for ray in rays)
        if sum(u) < sum(v):
            u, v = v, u
        g = gcd(*(u[i]*v[j]-u[j]*v[i] for i, j in combinations(range(len(slots)), 2)))
        pairs = tuple(zip(u, v, strict=True))
        c = next(k for k in range(g) if all((x+k*y) % g == 0 for x, y in pairs))
        a = tuple((x+c*y)//g for x, y in pairs)
        result.append((a, v, sum(u), sum(v), g, c))
    return result


def points(f, slots, others, limit):
    """Intersect a positive cone with the divisibility marks of unforced rows."""
    conditions = [(slots.index(i), p) for h in others for i, p in MARKS[h] if i in slots]
    for a, v, left, right, g, c in cones(f, slots):
        # Maintain x divisible by step and w = slope*x mod period.
        step = period = 1
        slope = 0
        for i, p in conditions:
            if v[i] % p == 0:
                if a[i] % p:
                    step = lcm(step, p)
                continue
            residue = -a[i]*pow(v[i], -1, p) % p
            if period % p == 0:
                # Two different slopes at the same prime force x = 0 mod p.
                if slope % p != residue:
                    step = lcm(step, p)
            else:
                offset = (residue-slope)*pow(period, -1, p) % p
                slope += offset*period
                period *= p
        for x in range(step, limit*g//left+1, step):
            initial = 1+((c+g*slope)*x-1) % (g*period)
            for y in range(initial, (limit*g-left*x)//right+1, g*period):
                w = (y-c*x)//g
                value = tuple(x*r+w*s for r, s in zip(a, v, strict=True))
                assert min(value) > 0 and sum(value) <= limit
                assert all(value[i] % p == 0 for i, p in conditions)
                yield value


def normal(a, b, c):
    """Signed minors of a three-by-four matrix."""
    x, y, z, u, v, w = (b[i]*c[j]-b[j]*c[i] for i, j in combinations(range(4), 2))
    return (a[1]*w-a[2]*v+a[3]*u, -a[0]*w+a[2]*z-a[3]*y,
            a[0]*v-a[1]*z+a[3]*x, -a[0]*u+a[1]*y-a[2]*x)


@cache
def normals():
    """Relax the projected word bound to l1 <= 4, allowing all signed permutations."""
    forms = list(short_forms(4))
    shapes = set()
    for a in {tuple(sorted(map(abs, row))) for row in forms}:
        for b, c in combinations(forms, 2):
            n = normal(a, b, c)
            if sum(x != 0 for x in n) >= 2:
                shapes.add(tuple(sorted(map(abs, primitive(n)))))
    # One nonzero entry cannot annihilate a positive target. Rank < 3
    # extends to rank three by adjoining coordinate units.
    words = set()
    for shape in shapes:
        for order in set(permutations(shape)):
            for v in product(*({x, -x} for x in order)):
                if v > (0,)*4:
                    words.add(v)
    assert (len(shapes), len(words)) == (195, 30_836)
    return words, {w[:2] for w in words}, {w[2:] for w in words}


def has_normal(values):
    words, left, right = normals()
    x, y, z, w = values
    partial = {}
    for a, b in left:
        partial.setdefault(-a*x-b*y, []).append((a, b))
    for c, d in right:
        for a, b in partial.get(c*z+d*w, ()):
            if (a, b, c, d) in words:
                return True
    return False


def possible(kappa, f):
    gaps = [T[f]-p for p in P]
    common = lcm(*gaps)
    target = [x*(common//d) for x, d in zip(kappa, gaps, strict=True)]
    return all(has_normal(part) for part in combinations(target, 4))


def check_two():
    """With a two-product row, exclude two other cheap unforced rows."""
    candidates = set()
    for f in FIELDS:
        # Field zero has no marks. If f differs from zero, at least one
        # of the two other cheap rows must have a nonzero index.
        marked = [h for h in FIELDS if h and h != f]
        for others in combinations(marked, 1 if f else 2):
            for kappa in points(f, SLOTS, others, LIMIT):
                if gcd(*kappa) == 1:
                    candidates.add((f, kappa))
    for f, kappa in candidates:
        remaining = [h for h in FIELDS if h != f and all(kappa[i] % p == 0 for i, p in MARKS[h])]
        assert len(remaining) >= 2
        assert sum(possible(kappa, h) for h in remaining) < 2
    assert len(candidates) == 761
    print("Two-product row, primitive candidates checked", len(candidates))


def divisors(fields):
    return tuple(lcm(*(p for f in fields for j, p in MARKS[f] if i == j)) for i in SLOTS)


def check_four():
    """Exclude four cheap rows with zero or one forced rows."""
    total = 0
    for group in combinations(FIELDS, 4):
        minimum = divisors(group)
        room = LIMIT-sum(minimum)
        if room < 0:
            continue
        for kappa in product(*(range(d, room+d+1, d) for d in minimum)):
            if sum(kappa) <= LIMIT:
                total += 1
                assert not all(possible(kappa, h) for h in group)

    projected = restored = 0
    distinct = set()
    for others in combinations(FIELDS, 3):
        minimum = divisors(others)
        if sum(minimum) > LIMIT:
            continue
        for f in set(FIELDS)-set(others):
            for i, p in MARKS[f]:
                # Deleting a forced axis drops the rational rank to at
                # most two. The removed coordinate can be restored freely.
                slots = tuple(j for j in SLOTS if j != i)
                for point in points(f, slots, others, LIMIT-minimum[i]):
                    projected += 1
                    for x in range(minimum[i], LIMIT-sum(point)+1, minimum[i]):
                        if x % p == 0:
                            continue
                        kappa = point[:i]+(x,)+point[i:]
                        restored += 1
                        distinct.add((kappa, others))
                        assert not all(possible(kappa, h) for h in others)
    assert (total, projected, restored, len(distinct)) == (220, 111, 851, 847)
    print("No forced rows, one forced projected, restored, distinct",
          total, projected, restored, len(distinct))


def price():
    # Without a two-product row at most three rows cost three, giving
    # 3*3+3*4. With a two-product row at most one other costs three,
    # giving 2+3+4*4. A whole row cannot fit one word on five inputs.
    best = max(16*(30-sum(rows))-8*(10-rows[0]-rows[1])
               for rows in combinations_with_replacement(range(2, 6), 6)
               if sum(rows) >= 21 and rows[1] >= 3)
    assert best == 112
    print("Bridge product floor, 16-step saving ceiling", 21, best)
    # With the explicit level and two extraction shifts the output
    # needs at least 6 + max(row cuts) + pivots + 2 narrow operations.
    # Twice-wide units are integral. The thresholds below are the
    # fixed-transform diagnostics (percent rounded to three decimals).
    carry = Fraction("2475.990955")
    thresholds = [Fraction("0.12414"), Fraction("0.11952")]
    for cuts in range(5, 11):
        minimum = 9+(cuts+4)//5
        gross = 2*best+30*(7+cuts)
        ceiling = gross-15*(minimum-9)
        elapsed, cpu = (9+(gross-2*carry*t)//15 for t in thresholds)
        assert elapsed == 2*cuts-4 and cpu == 2*cuts-2
        print("Cuts, minimum narrow, ceiling, max narrow for elapsed and CPU",
              cuts, minimum, ceiling/2, elapsed, cpu)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    assert len(planes(SLOTS)) == 862
    assert [len(planes(tuple(j for j in SLOTS if i != j))) for i in range(1, 5)] == [920, 729, 412, 412]
    assert possible((175, 138, 280, 450, 130), 3)
    check_two()
    check_four()
    price()
