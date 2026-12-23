"""Exact failures for unrestricted spacings in the thirteen-row cube-ending problem.

Run python3 -B prime_thirteen_endings_count.py with assertions enabled.
At h = k-1, every tie is F(t) = 0 modulo 10**h. Decompose its roots at
2 and 5 separately. At depth 24 all distinct pairs of local roots separate.
A second congruence traversal checks the boundary without assigning roots.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

DEPTH = 24


def valuation(n, p):
    assert n
    result = 0
    while n % p == 0:
        result += 1
        n //= p
    return result


def profiles():
    # Cancel common rows and orient unequal sizes by the larger set. The
    # constant term before division by ten forces the size difference.
    subsets = [[] for _ in range(14)]
    for n, group in enumerate(subsets):
        for rows in combinations(range(-6, 7), n):
            mask = sum(1 << (r+6) for r in rows)
            group.append((mask, sum(rows), sum(r*r for r in rows), sum(r**3 for r in rows)))
    cases = {}
    identities = pairs = 0
    for gap in (0, 10):
        for n in range(int(gap == 0), (13-gap)//2+1):
            for left, x, y, z in subsets[n+gap]:
                for right, u, v, w in subsets[n]:
                    if left & right or (gap == 0 and right >= left):
                        continue
                    middle = bool((left | right) & 64)
                    f = gap//10, 3*(x-u), 30*(y-v), 100*(z-w)
                    g = gcd(*f)
                    if not g:
                        assert not middle
                        identities += 1
                        continue
                    pairs += 1
                    d = next(i for i, c in enumerate(f) if c)
                    sign = 1 if f[d] > 0 else -1
                    last = max(i for i, c in enumerate(f) if c)
                    q = tuple(sign*x//g for x in f[d:last+1])
                    # F = ±g t^d Q. Only the 2 and 5 parts of g matter.
                    key = d, q, valuation(g, 2), valuation(g, 5)
                    cases[key] = middle or cases.get(key, False)
    assert (identities, pairs, len(cases)) == (2, 106910, 62872)
    return cases


def evaluate(f, x):
    total = 0
    for c in reversed(f):
        total = total*x+c
    return total


def derivative(f, x):
    return sum(i*c*x**(i-1) for i, c in enumerate(f) if i)


def shift(f, x, step):
    # Coefficients after substituting x + step*u.
    a, b, c, d = f+(0,)*(4-len(f))
    return (a+x*(b+x*(c+x*d)), step*(b+x*(2*c+3*x*d)),
            step**2*(c+3*x*d), step**3*d)[:len(f)]


def lift(f, root, p):
    precision = 1
    while precision < DEPTH:
        precision = min(2*precision, DEPTH)
        mod = p**precision
        root = (root-evaluate(f, root)*pow(derivative(f, root), -1, mod)) % mod
    return root


def root_key(q, p, root):
    # When different polynomials share a root, verify it as an exact
    # rational number. Otherwise require identical normalized polynomials.
    candidates = []
    if len(q) == 2:
        candidates.append(Fraction(-q[0], q[1]))
    if len(q) == 3:
        a, b, c = q
        disc = b*b-4*a*c
        if disc >= 0 and isqrt(disc)**2 == disc:
            candidates = [Fraction(-b+sign*isqrt(disc), 2*c) for sign in (-1, 1)]
    if candidates:
        matches = {r for r in candidates if (root*r.denominator-r.numerator) % p**DEPTH == 0}
        assert len(matches) == 1
        return matches.pop()
    return q


def local(d, q, p):
    """Each root gives (residue, multiplicity, valuation of its cofactor, key).

    The first return value bounds all discarded valuations and the thresholds
    at which the retained neighborhoods have their stated formulas.
    """
    v = valuation(q[0], p)
    # If p^cut divides t, Q(t) has the valuation of Q(0). Otherwise write
    # t=p^r u with u a unit and visit the finite list r=0,...,cut-1.
    cut = max([0]+[(v-valuation(c, p))//i+1 for i, c in enumerate(q) if i and c])
    roots = []
    boundary = 0
    if d:
        boundary = v+d*max(0, cut-1)
        roots.append((0, d, v, Fraction(0)))
    else:
        assert q[0] == 1
        cut = 1

    def visit(f, offset, depth, paid, units):
        nonlocal boundary
        # t=offset+p^depth u. On this branch the valuation of t^d Q(t)
        # equals paid plus that of f(u).
        common = valuation(gcd(*f), p)
        paid += common
        f = tuple(c//p**common for c in f)
        boundary = max(boundary, paid)
        for digit in range(int(units), p):
            if evaluate(f, digit) % p:
                continue
            assert depth < DEPTH
            if derivative(f, digit) % p:
                root = (offset + p**depth*lift(f, digit, p)) % p**DEPTH
                assert evaluate(q, root) % p**DEPTH == 0 and paid >= depth
                roots.append((root, 1, paid-depth, root_key(q, p, root)))
            else:
                visit(shift(f, digit, p), offset+digit*p**depth, depth+1, paid, False)

    for r in range(cut):
        visit(shift(q, 0, p**r), 0, r, d*r, True)
    assert len({a for a, *_ in roots}) == len(roots)
    return boundary, roots


def direct(f, p, h):
    """Solve the original local congruence without splitting off zero.

    A cylinder (a,b) means t=a mod p^b. Enumerate all digits at singular
    nodes. Lift regular roots one digit at a time, with the original slope.
    """
    result = set()

    def search(poly, need, offset, step):
        g = valuation(gcd(*poly), p)
        need -= g
        if need <= 0:
            result.add((offset, step))
            return
        poly = tuple(c//p**g for c in poly)
        for digit in range(p):
            if evaluate(poly, digit) % p:
                continue
            slope = derivative(poly, digit) % p
            if not slope:
                search(shift(poly, digit, p), need, offset+step*digit, step*p)
                continue
            inverse = pow(-slope, -1, p)
            root = digit
            modulus = p
            if root or poly[0]:
                for _ in range(1, need):
                    root += modulus*((evaluate(poly, root)//modulus)*inverse % p)
                    modulus *= p
            else:
                modulus = p**need
            result.add((offset+step*root, step*modulus))

    search(f, h, 0, 1)
    return result


def check_local(d, q, p, scale, roots):
    f = (0,)*d + tuple(c*p**scale for c in q)
    predicted = set()
    for a, m, b, _ in roots:
        exponent = (DEPTH-b-scale+m-1)//m
        modulus = p**exponent
        predicted.add((a % modulus, modulus))
    assert direct(f, p, DEPTH) == predicted


def classify():
    all_pairs = defaultdict(set)
    center = defaultdict(set)
    labels = {}
    largest = 0
    for (d, q, u, v), middle in profiles().items():
        b2, roots2 = local(d, q, 2)
        b5, roots5 = local(d, q, 5)
        largest = max(largest, b2+u, b5+v)
        check_local(d, q, 2, u, roots2)
        check_local(d, q, 5, v, roots5)
        for (x, r, b, tag2), (y, s, c, tag5) in product(roots2, roots5):
            key = x, y
            # A common prefix alone does not establish equality. Equal tags
            # give exact rationals or the same polynomial in a ball where its
            # root is unique by the nonsingular lift.
            assert labels.setdefault(key, (tag2, tag5)) == (tag2, tag5)
            rec = r, b+u, s, c+v
            all_pairs[key].add(rec)
            if middle:
                center[key].add(rec)
    assert largest == 15
    assert (len(center), len(all_pairs)) == (12453, 17629)
    print("Local formulas valid for h >=", largest+1)
    return center, all_pairs


def sizes(record, h):
    # Number of residues modulo p^h is p^(h-ceil((h-b)/r)).
    r, b, s, c = record
    return ((r-1)*h+b)//r, ((s-1)*h+c)//s


def same_root(rectangles):
    """Union of local rectangles about one fixed pair of roots."""
    area = 0
    previous = 0
    for i, j in sorted(set(rectangles), reverse=True):
        height = 5**j
        if height > previous:
            area += 2**i*(height-previous)
            previous = height
    return area


def formula(boxes, h):
    origin = boxes[0, 0]
    triple = same_root(sizes(rec, h) for rec in origin if rec[0] == 3)
    assert triple == same_root(sizes(rec, h) for rec in origin)
    constant = two = five = 0
    for key, records in boxes.items():
        if key == (0, 0):
            continue
        simple, mixed = [], []
        types = set()
        for rec in records:
            r, _, s, _ = rec
            if r == s == 1:
                simple.append(sizes(rec, h))
            else:
                types.add((r, s))
                mixed.append(sizes(rec, h))
        if not mixed:
            constant += same_root(simple)
            continue
        # At the increasing coordinate all mixed balls now contain every
        # simple ball. The overlap with the simple rectangles stays fixed.
        growing = same_root(mixed)
        if types == {(2, 1)}:
            assert all(a <= i for a, _ in simple for i, _ in mixed)
            assert growing % 2**(h//2) == 0
            two += growing//2**(h//2)
        else:
            assert types == {(1, 2)}
            assert all(b <= j for _, b in simple for _, j in mixed)
            assert growing % 5**(h//2) == 0
            five += growing//5**(h//2)
        constant += same_root(simple+mixed)-growing
    return triple, constant, two, five


def interval(value, p, h, size):
    # Reverse the low digits to turn one p-adic cylinder into a real interval.
    start = 0
    for _ in range(h-size):
        value, digit = divmod(value, p)
        start = p*start+digit
    length = p**size
    return start*length, (start+1)*length


def union(boxes, h):
    """Sweep the actual rectangles, permitting intersections across root pairs."""
    assert 16 <= h <= DEPTH
    events = []
    coords = set()
    for (x, y), records in boxes.items():
        for a, b in {sizes(rec, h) for rec in records}:
            left, right = interval(x, 2, h, a)
            bottom, top = interval(y, 5, h, b)
            events.append((left, bottom, top, 1))
            events.append((right, bottom, top, -1))
            coords.update((bottom, top))
    coords = sorted(coords)
    index = {value: i for i, value in enumerate(coords)}
    covers = [0]*(4*len(coords))
    length = [0]*len(covers)

    def update(low, high, delta, node, a, b):
        if low <= a and b <= high:
            covers[node] += delta
        else:
            mid = (a+b)//2
            if low < mid:
                update(low, high, delta, node*2, a, mid)
            if mid < high:
                update(low, high, delta, node*2+1, mid, b)
        if covers[node]:
            length[node] = coords[b]-coords[a]
        elif a+1 == b:
            length[node] = 0
        else:
            length[node] = length[node*2]+length[node*2+1]

    area = last = 0
    for x, bottom, top, delta in sorted(events):
        area += (x-last)*length[1]
        update(index[bottom], index[top], delta, 1, 0, len(coords)-1)
        last = x
    assert length[1] == 0
    return area


def main():
    center, all_pairs = classify()
    for name, boxes in (("Center", center), ("Three totals", all_pairs)):
        print(name, "pairs", len(boxes))
        # At the origin, the cubic exponent increases by four every six
        # digits, versus three for a double root and zero for a simple root.
        # Checking six consecutive widths suffices for permanent containment.
        for h in range(DEPTH-1, DEPTH+5):
            triple, fixed, two, five = formula(boxes, h)
            model = [(6, 3)] if name == "Center" else [(6, 3), (7, 2)]
            assert triple == same_root(((2*h+a)//3, (2*h+b)//3) for a, b in model)
            if h <= DEPTH:
                actual = union(boxes, h)
                summed = triple+fixed+two*2**(h//2)+five*5**(h//2)
                assert (actual < summed if h < DEPTH else actual == summed)
                print("h", h, "pure, constant, two, five", triple, fixed, two, five,
                      "union", actual, "overlap", summed-actual)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
