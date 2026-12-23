"""Exact moments, affine restrictions and convex emptiness on the signed norm arc."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from prime_norm_window_wheel_quarticgaussian import value
from prime_norm_window_wheel_quarticthreeforms import LOW


def powers(bound):
    return [1 << i for i in range(bound.bit_length())]


def order(n):
    return (n & -n).bit_length()-1


def graph(q, constant):
    inverse = {(h+4*h*h) % q: h for h in range(q)}
    assert len(inverse) == q
    return [inverse[(constant-w*w) % q] for w in range(q)]


def differences(h):
    q = len(h)
    comparisons = 0
    for t in range(1, q):
        d = min(q, 2 << order(t))
        delta = [(h[(w+t) % q]-h[w]) % q for w in range(q)]
        assert set(Counter(delta).values()) == {d}
        assert len({n % d for n in delta}) == 1
        for s in range(1, q):
            expected = min(q, d << order(s))
            for w in range(q):
                n = (delta[(w+s) % q]-delta[w]) % q
                assert (n & -n if n else q) == expected
                comparisons += 1
    return comparisons


def variance(h, side, step):
    q = len(h)
    total = squares = empty = 0
    for i in range(q):
        for s in range(step):
            offset = (s-i) % step
            column = [0]*q
            for j in range(offset, side, step):
                column[h[(i+j) % q]] += 1
            count = sum(column[:side])
            for j in range(q):
                total += count
                squares += count*count
                empty += not count
                count += column[(j+side) % q]-column[j]
    assert total == q*side*side
    return squares-side**4//step, empty


def moments():
    windows = mixed = examples = 0
    for q in (4, 8, 16, 32, 64):
        for constant in (0, 1, q-3):
            h = graph(q, constant)
            mixed += differences(h)
            for side in powers(q):
                for step in powers(side):
                    result, empty = variance(h, side, step)
                    assert result == side**2*(q-side)
                    assert empty*side**2 <= q*q*step*step*(q-side)
                    windows += step*q*q
                    examples += 1
    flat = variance([0]*16, 8, 2)[0]
    assert flat != 8**2*(16-8)
    print("Mixed differences, moments, windows, flat", mixed, examples, windows, flat)


def cosets(points, q):
    for step in powers(q):
        residues = {w % step for w in points}
        if len(points)*step == q*len(residues):
            assert len(residues) <= 2
            return step, residues
    raise AssertionError("Incomplete trace")


def audit(h, forms, index, counts):
    q = len(h)
    traces = defaultdict(list)
    for w, z in enumerate(h):
        traces[tuple((r*w+s*z) % d for r, s, d in forms)].append(w)
    for points in traces.values():
        step, residues = cosets(points, q)
        assert index <= step*min(q, 2*step**2)
        if len(residues) == 2:
            i, j = residues
            gap = 1 << order(i-j)
            assert gap <= step//4 and index <= step*gap**2
        counts[len(residues)] += 1


def traces():
    counts = Counter()
    sharp = Counter()
    for q in (4, 8, 16, 32):
        forms = []
        for d in powers(q)[1:]:
            forms.extend((r, 1, d) for r in range(d))
            forms.extend((1, s, d) for s in range(0, d, 2))
        for constant in (0, 1, q-3):
            h = graph(q, constant)
            for form in forms:
                audit(h, (form,), form[2], counts)
            if q <= 16:
                for f, g in combinations(forms, 2):
                    index = len({((f[0]*x+f[1]*y) % f[2], (g[0]*x+g[1]*y) % g[2])
                                 for x in range(q) for y in range(q)})
                    audit(h, (f, g), index, counts)
            for step in powers(q):
                level = min(q, 2*step**2)
                slope = (h[step % q]-h[0])//step
                points = [w for w in range(0, q, step) if (h[w]-h[0]-w*slope) % level == 0]
                assert cosets(points, q) == (step, {0})
                sharp[1] += 1
                for gap in powers(step//4):
                    if step*gap > q:
                        continue
                    slope = (h[gap]-h[0])//gap
                    points = [w for w in range(0, q, gap)
                              if (h[w]-h[0]-w*slope) % (step*gap) == 0]
                    assert cosets(points, q) == (step, {0, gap})
                    sharp[2] += 1
    print("Nonempty affine traces and sharp examples", dict(counts), dict(sharp))


def height(n, w, sign):
    """Nearest integer on the signed h arc, ties rounded upward."""
    rad = n-16*w*w
    r = isqrt(rad)
    signed = r if sign > 0 else -r-(r*r != rad)
    return (signed+3)//8


def triangles():
    tested = 0
    for a in (12, 16, 25, 35):
        m = 1 << (2*a-4)
        for t, v, sign in product((-1, 1), (-239, 239), (-1, 1)):
            n = value(a, v, t)
            for width in (1 << (a+1), m//128, m//64):
                side = width*width//m
                center = 5*m//2
                for left, right in ((16*width, 16*width), (16*width, m//2-1),
                                    (m//2, 16*width), (m//2, m//2-1)):
                    ends = (center-left, center, center+right)
                    for offsets in product((-1, 1), repeat=3):
                        # Use outward integer envelopes of the exact arc ±1.
                        y = []
                        for w, offset in zip(ends, offsets):
                            rad = n-16*w*w
                            lower = isqrt(rad)
                            upper = lower+(lower*lower != rad)
                            bound = upper if sign*offset > 0 else lower
                            y.append(Fraction(sign*bound-1, 8)+offset)
                        l, c, r = y
                        outer = (r-l)/(left+right)
                        inner = (r-c)/right
                        assert abs(outer) < 1
                        for start in (0, width-1):
                            low, high = [], []
                            for j in (start, start+side):
                                b = l+(left+j)*outer
                                e = c+j*inner
                                low.append(min(b, e))
                                high.append(max(b, e))
                            assert min(high)-max(low) > 2*side
                            tested += 1
    print("Triangle and tolerance checks", tested)


def cover(a, v, s, sign):
    """Optimum consecutive axis-aligned cover of the rounded arc."""
    m = 1 << (2*a-4)
    n = value(a, v, (-1)**a*s)
    h = graph(m, (n-1)//16)
    nearest = [height(n, 2*m+w, sign) for w in range(m)]
    visits = queries = actual = 0
    i = 0
    while i < m:
        queries += 1
        end = i
        for j in range(i, m):
            lo, hi = sorted((nearest[i], nearest[j]))
            if any(lo+(h[k]-lo) % m <= hi for k in range(i, j+1)):
                break
            end = j+1
        if end == i:
            visits += 1
            actual += (1+8*nearest[i])**2+16*(2*m+i)**2 == n
            end += 1
        i = end
    direct = sum((1+8*hh)**2+16*(2*m+w)**2 == n for w, hh in enumerate(nearest))
    assert actual == direct
    return queries, visits, actual


def small_covers():
    for a in (6, 7, 8):
        cases = [cover(a, v, s, sign) for v, s in ((-55, 1), (25, -1)) for sign in (-1, 1)]
        print("Rounded arc, a, positions, covers, visits, hits", a, 1 << (2*a-4), cases)


def price():
    n = 2*LOW-4
    for extra in (0, 27434237, 50000000):
        k = (5*n+3*extra+4+5)//6
        assert 6*(k-1) < 5*n+3*extra+4 <= 6*k
        assert 2*k >= n and k+7 < n
        print("Extra bits, log A0, strict floor in bits", extra, k, n-k-7)
    assert 1/(1-2**(-.5)) < 4


if __name__ == "__main__":
    price()
    moments()
    traces()
    triangles()
    small_covers()
