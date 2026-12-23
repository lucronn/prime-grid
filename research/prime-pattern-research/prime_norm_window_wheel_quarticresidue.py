"""Recover quartic labels from an even-coordinate residue shared by a strip."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import fmpz_mat

from prime_norm_window_wheel_quarticcrossheight import LABELS, common_root, decode
from prime_norm_window_wheel_quarticgaussian import KNOWN, value
from prime_norm_window_wheel_quarticthreeforms import HIGH, LOW


ODD_SQUARES = {i*i: i for i in range(1, 240, 2)}


def dot(p, q):
    return p[0]*q[0]+p[1]*q[1]


def det(p, q):
    return p[0]*q[1]-p[1]*q[0]


def order(n):
    return (n & -n).bit_length()-1


def breaks(terms, span):
    """When can two distinct degrees jointly attain the lowest valuation?"""
    lines = [(degree, order(c)) for degree, c in terms.items() if c]
    for (i, u), (j, v) in combinations(lines, 2):
        g, rem = divmod(v-u, i-j)
        if rem == 0 and 0 <= g <= span and all(k*g+w >= i*g+u for k, w in lines):
            yield g


def fourth_terms(coefficient, leading, h):
    # Only orders matter. Past 16 extra bits at most one odd square can match.
    c = coefficient << (2*h)
    if order(c) != order(leading):
        yield c-leading
        return
    shift = order(leading)
    for extra in range(16):
        yield 1 << (shift+extra)
    residue = (leading >> shift)*pow(c >> shift, -1, 65536) % 65536
    odd = ODD_SQUARES.get(residue)
    if odd and odd << h <= 239:
        yield c*odd*odd-leading


def sextic_gaps(origin, cubic, linear, scale, x, span):
    gaps = set()
    for h in range(8):
        terms = {6: dot(cubic, cubic), 5: 2*dot(cubic, linear) << h,
                 3: 2*dot(cubic, origin)-scale**2*x**3,
                 2: (2*dot(linear, origin)-scale**2*x**2) << h,
                 0: dot(origin, origin)-scale**2}
        for term in fourth_terms(dot(linear, linear), scale**2*x**4, h):
            terms[4] = term
            gaps.update(breaks(terms, span))
    assert len(gaps) <= 120
    return gaps


def quadratic(a, b, c):
    disc = b*b-4*a*c
    if disc < 0:
        return
    root = isqrt(disc)
    if root*root == disc:
        for signed in {root, -root}:
            q, rem = divmod(signed-b, 2*a)
            if not rem:
                yield q


def intersections(point, direction, scale, norm):
    """Exact signed integer points on an affine point or line and a circle."""
    if direction is None:
        if all(p % scale == 0 for p in point):
            yield tuple(p//scale for p in point)
        return
    length = dot(direction, direction)
    offset, rem = divmod(det(point, direction), scale)
    disc = norm*length-offset*offset
    if rem or disc < 0:
        return
    root = isqrt(disc)
    if root*root != disc:
        return
    u, w = direction
    for signed in {root, -root}:
        xx, yy = offset*w+signed*u, -offset*u+signed*w
        if xx % length == yy % length == 0:
            yield xx//length, yy//length


def short_rows(x0, y0, a, span, ell):
    """Use one exact containment certificate across all labels."""
    x, d, t = 1 << a, 1 << ell, 1 << span
    p = x*x//d
    m = p//2
    constant, rem = divmod(1-x0*x0-y0*y0, 2*p)
    assert not rem
    inverse = pow(x0, -1, m)
    bounds = [2*d*t*t, 2*d*t*t, t**3, 256*t*t, 1]
    scale = max(bounds)
    weights = [scale//b for b in bounds]
    coeff = [m, -y0, d*x//2, d//2, constant]
    data = []
    for i, n in enumerate(coeff):
        row = [0]*5
        row[i] = weights[i]
        row[0] = weights[0]*(m if i == 0 else n*inverse % m)
        data.append(row)
    basis = fmpz_mat(data)
    reduced, transform = basis.lll(transform=True, gram="exact")
    assert transform*basis == reduced and abs(transform.det()) == 1
    gram = reduced*reduced.transpose()
    prev = 1
    keep = 0
    for i in range(1, 6):
        volume = int(fmpz_mat([row[:i] for row in gram.tolist()[:i]]).det())
        if volume <= 5*scale**2*prev:
            keep = i
        prev = volume
    rows = []
    for scaled in reduced.tolist()[:keep]:
        assert sum(int(v)**2 for v in scaled) <= 12**2*scale**2
        assert all(v % w == 0 for v, w in zip(scaled, weights))
        u, w, s, c, h = [int(v)//j for v, j in zip(scaled, weights)]
        rows.append([h, s, c, h*x0+p*u, h*y0+p*w])
    if rows:
        assert fmpz_mat([[h, xx, yy] for h, _, _, xx, yy in rows]).rank() == keep
    return rows


def chart(rows):
    matrix, scale, _ = fmpz_mat(rows).rref()
    result = {}
    for raw in matrix.tolist():
        row = tuple(map(int, raw))
        if any(row):
            pivot = next(i for i, v in enumerate(row) if v)
            assert row[pivot] == scale
            result[pivot] = row
    return int(scale), result


def labels(scale, pivots, a, span):
    x = 1 << a
    origin = pivots[0]
    linear = pivots.get(2)
    cubic = pivots.get(1)
    kernel = pivots.get(3, pivots.get(4))
    if cubic and linear:
        gaps = sextic_gaps(origin[3:], cubic[3:], linear[3:], scale, x, span)
    elif cubic:
        gaps = set()
        for h in range(8):
            gaps.update(breaks({3: cubic[2], 2: -scale << h, 0: origin[2]}, span))
    else:
        s, rem = divmod(origin[1], scale)
        if rem or not s or order(s) % 3 or abs(s) != 1 << order(s):
            return
        g = order(s)//3
        if g > span:
            return
        gaps = {g}
    for g in gaps:
        for t in (-1, 1):
            s = t << (3*g)
            if not cubic and s*scale != origin[1]:
                continue
            point = origin[3:]
            if cubic:
                point = tuple(o+s*b for o, b in zip(point, cubic[3:]))
            if not linear:
                c = origin[2]+(s*cubic[2] if cubic else 0)
                v, rem = divmod(c, scale << (2*g))
                if not rem:
                    yield g, v, t, point, kernel
                continue
            vector = tuple(b << (2*g) for b in linear[3:])
            if kernel:
                # The coefficient gradient has norm 2/X² when a hit exists.
                direction = kernel[3:]
                center = -det(point, direction)//det(vector, direction)
                choices = range(center-2, center+4)
            else:
                choices = quadratic(dot(vector, vector),
                                    2*dot(point, vector)-scale**2*(x << g)**2,
                                    dot(point, point)-scale**2*value(a+g, 0, t))
            for v in choices:
                q = tuple(o+v*b for o, b in zip(point, vector))
                yield g, v, t, q, kernel


def solve_chart(rows, x0, y0, p, a, span):
    if not rows or all(row[0] == 0 for row in rows):
        return set()
    scale, pivots = chart(rows)
    if 3 in pivots and 4 in pivots:
        return set()  # The constant coefficient gradient would be zero.
    found = set()
    for g, v, t, point, kernel in labels(scale, pivots, a, span):
        height = a+g
        if (v, (-1)**height*t) not in LABELS:
            continue
        n = value(height, v, t)
        direction = kernel[3:] if kernel else None
        for xx, yy in intersections(point, direction, scale, n):
            if xx % p == x0 and yy % p == y0 and xx and yy and xx*xx+yy*yy == n:
                found.add((height, v, t, abs(xx), abs(yy)))
    return found


def recover(y, a, span, ell, stats):
    assert ell >= 1 and span >= 0 and 3*ell+7*span+25 <= a
    bits = 2*a-ell
    p = 1 << bits
    y0 = min(y % p, -y % p)
    assert y0 % 4 == 0
    x0 = common_root(y0*y0, (bits+2)//2) % p
    rows = short_rows(x0, y0, a, span, ell)
    stats[len(rows), any(row[0] for row in rows)] += 1
    return solve_chart(rows, x0, y0, p, a, span)


def expand(y, a, span, ell):
    p = 1 << (2*a-ell)
    high = a+span
    end = (1 << (2*high))+(1 << high)
    found = set()
    for residue in {y % p, -y % p}:
        for yy in range(residue or p, end+1, p):
            pairs, _ = decode(yy, a, high)
            found.update((*pair, yy) for pair in pairs)
    return found

CONFIRMATION = (
    (111, -34, -1,
     6523459902920007983918157849357845908126394857940601301451113563167,
     1694665501941403971903997207831742507792942812693774542923365267640),
    (113, -130, -1,
     94282917077008810691705932681860560945904712339430275098609072374105,
     52346452947449941132283301374342266129188582837833128732377436072292),
    (116, -77, -1,
     1115929452655623406302972464836054724389657837828337879237729726396455,
     6810932688856395821779492118949524759308866879821424373024444234931012),
)


def planar(y, a, span, ell):
    """One common approximate direction, independently scan every label."""
    d, x = 1 << ell, 1 << a
    p = x*x//d
    m = p//2
    y0 = min(y % p, -y % p)
    x0 = common_root(y0*y0, (p.bit_length()+1)//2) % p
    inverse = pow(x0, -1, m)
    before, last = m, 0
    u, w = -y0*inverse % m, 1
    while u*u > m:
        quotient, rem = divmod(before, u)
        before, u = u, rem
        last, w = w, last-quotient*w
    assert (u*x0+w*y0) % m == 0 and w*w <= m
    norm = u*u+w*w
    offset = (1-x0*x0-y0*y0)//(2*p)
    base = -w*inverse*offset % m
    step = -w*inverse*(d//2) % m
    found = set()
    for g in range(span+1):
        height = a+g
        bound = (2*d << (2*g))*(abs(u)+abs(w))
        assert 2*bound < m
        center = (step*x << (3*g)) % m
        delta = (step << (2*g)) % m
        for v, sign in LABELS:
            t = (-1)**height*sign
            h = (base+t*center+v*delta+m//2) % m-m//2
            if abs(h) > bound:
                continue
            cross = u*y0-w*x0+p*h
            disc = norm*value(height, v, t)-cross*cross
            if disc < 0:
                continue
            root = isqrt(disc)
            if root*root != disc:
                continue
            for signed in {root, -root}:
                xx, rx = divmod(signed*u-cross*w, norm)
                yy, ry = divmod(signed*w+cross*u, norm)
                if not rx and not ry and xx and yy and xx % p == x0 and yy % p == y0:
                    found.add((height, v, t, abs(xx), abs(yy)))
    return found


def confirmation(known):
    a, span, ell = 111, 5, 16
    p = 1 << (2*a-ell)
    stats = Counter()
    rng = Random(111116)
    randoms = [rng.randrange(p//4)*4 for _ in range(16)]
    groups = {"positive": [row[-1] for row in known],
              "random": randoms, "boundary": [0, 4, p//2, p//2-4]}
    for row in known:
        height, v, t, odd, y = row
        n = value(height, v, t)
        assert odd*odd+y*y == n and gcd(odd, y) == 1
        assert (n-1) >> order(n-1) < 1 << order(n-1)
        assert pow(3, (n-1)//2, n) == n-1
    for group, cases in groups.items():
        expected = None
        times = Counter()
        for method in (planar, recover, recover, planar):
            args = (stats,) if method == recover else ()
            start = process_time()
            actual = [method(y, a, span, ell, *args) for y in cases]
            times[method.__name__] += process_time()-start
            if expected is None:
                expected = actual
            assert actual == expected
        if group == "positive":
            assert all(pair in found for pair, found in zip(known, expected))
        print("Held-out", group, len(cases), sum(map(len, expected)), dict(times))
    print("Held-out short spans", dict(stats))


def polynomial_controls():
    # Check resonances separately, including a vanishing fourth coefficient.
    checks = vanished = 0
    for c in (1, 9, 25, 240**2+1, 65537, (1 << 38)+1):
        for leading in (1, 9, 25, 4, 81, 225, 239**2, 1 << 14, 1 << 26):
            for h in range(8):
                possible = {order(n) for n in fourth_terms(c, leading, h)}
                for v in range(1 << h, 240, 2 << h):
                    n = c*v*v-leading
                    assert order(n) in possible
                    checks += 1
                    vanished += n == 0
    # Force a zero at one exact signed height, then compare all nearby heights.
    rng = Random(435)
    planted = total = 0
    for _ in range(120):
        g = rng.randrange(64)
        v = rng.choice(sorted(LABELS))[0]
        j = rng.choice((-1, 1)) << g
        coeffs = {i: rng.randrange(-4096, 4097) for i in (2, 3, 4, 5, 6)}
        leading = 1 << rng.randrange(12)
        coeffs[5] *= v
        coeffs[4] = (abs(coeffs[4])+1)*v*v-leading
        coeffs[2] *= v
        coeffs[0] = -sum(c*j**i for i, c in coeffs.items())
        choices = set(breaks(coeffs, 63))
        for m in range(64):
            for sign in (-1, 1):
                if sum(c*(sign << m)**i for i, c in coeffs.items()) == 0:
                    assert m in choices
                    planted += 1
                total += 1
    print("Fourth terms, exact cancellations, evaluations, roots", checks, vanished, total, planted)


def chart_controls():
    a, span, ell = 69, 2, 5
    x = 1 << a
    p = 1 << (2*a-ell)
    checks = 0
    for v, t, odd, y in KNOWN:
        source = [1, t*8, v*4, odd, y]
        axes = ([0, 0, 0, 7, -2], [0, 1, 2, 31, 5], [0, 0, 1, x*x//2, 0])
        cases = [[], [axes[0]], [axes[1]], [axes[2]], [axes[0], axes[1]],
                 [axes[1], axes[2]], [axes[2], [0, 0, 0, 0, 1]]]
        for directions in cases:
            found = solve_chart([source, *directions], odd % p, y % p, p, a, span)
            assert found == {(70, v, t, odd, y)}, (v, directions, found)
            checks += 1
    print("Planted point, line and plane recoveries", checks)


def comparisons():
    a, span = 69, 1
    rng = Random(434435)
    stats = Counter()
    for ell in (1, 3, 5, 7, 10):
        p = 1 << (2*a-ell)
        cases = [y for _, _, _, y in KNOWN]
        if ell <= 5:
            cases.extend((0, 4, 8, p//2, p//2-4, p-4))
            cases.extend(4*rng.randrange(p//4) for _ in range(8))
        def run(method):
            start = process_time()
            actual = [method(y, a, span, ell) for y in cases]
            return actual, process_time()-start

        def partial(y, height, gap, depth):
            return recover(y, height, gap, depth, stats)

        ref, slow = run(expand)
        first, fast = run(partial)
        second, again = run(partial)
        check, back = run(expand)
        assert ref == first == second == check
        for results, pair in zip(ref, KNOWN):
            assert (70, *pair) in results
        print("Depth, cases, hits, expansion and partial CPU", ell, len(cases),
              sum(map(len, ref)), slow+back, fast+again)
    print("Short rows and affine availability", dict(stats))


def scales():
    gap = HIGH-LOW
    ell = (LOW-7*gap-25)//3
    assert 3*ell+7*gap+25 <= LOW and 127+51*gap <= LOW
    assert 2*ell+9*gap+25 <= LOW
    assert 3*(ell+2*gap)+25 <= HIGH
    assert 2*LOW-2*ell > 2*ell+8*gap+41
    assert 2*LOW+2-4*ell-11-5*gap > 2*ell+8*gap+24
    assert 2*LOW-3*ell-4*gap-5 > 3*ell+6*gap+13
    assert 8*3*6*2**16+1912*2+4*3*18*239 < 2**24
    assert 12**4*2*4*256 < 2**26
    print("Exponents, omission, residue, class count exponent", HIGH-LOW+1,
          ell, 2*LOW-ell, 2*LOW-ell-3)
    # Outside the proven range, coarser classes merge actual shared pairs.
    collisions = Counter()
    for y in (32704, 266240, 745472, 203156, 832796):
        p = 1 << 4
        pairs, _ = decode(y, 12, 14)
        for height, v, t, odd in pairs:
            assert odd*odd+y*y == value(height, v, t)
        collisions[min(y % p, -y % p)] += len(pairs)
    assert max(collisions.values()) >= 3
    print("Outside-range planted multiplicities", dict(collisions))


if __name__ == "__main__":
    scales()
    polynomial_controls()
    chart_controls()
    comparisons()
    confirmation(CONFIRMATION)
