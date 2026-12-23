"""Replay the dyadic class rotation, shared 3D projection and residual solve."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import isqrt
from random import Random

from prime_norm_half_batch import add, clip, cross, dot, projection, reduced_basis
from prime_norm_half_curve import order
from prime_norm_half_jump import positive
from prime_norm_half_lottery_intervals import invert
from prime_norm_half_lottery_pull import first, second
from prime_norm_half_lottery_relabel import unaries
from prime_norm_prefix import H
from theta_decode import Field


def rotation(origin, base):
    """Lift one point, then traverse the conic using a fixed rational rotation."""
    precision = 4*base**2
    v, t = 0, invert(origin, precision)
    for _ in range(base):
        yield v, t
        x, y = 12*v-1, 16*t+3
        # Exact division by 49 modulo a power of two needs only a small carry.
        v, t = v-div49(8*x+y, precision), t+div49(x-6*y, precision)
        v, t = v % precision, t % precision
    assert v % base == 0


def div49(value, modulus):
    correction = -value*pow(modulus, -1, 49) % 49
    return (value+correction*modulus)//49


def simple(a, b, c, root, modulus):
    """Newton lift from one simple root modulo two."""
    size = 2
    while size < modulus:
        size = min(size**2, modulus)
        value = (a*root+b)*root+c
        root = (root-value*pow(2*a*root+b, -1, size)) % size
    return root


def progressions(a, b, c, bits):
    """Return disjoint (start, period) pairs for every root modulo 2^bits."""
    common = min([bits]+[order(x) for x in (a, b, c) if x])
    if common == bits:
        return [(0, 1)]
    bits -= common
    a, b, c = a >> common, b >> common, c >> common
    modulus = 2**bits
    if b % 2:
        return [(simple(a, b, c, r, modulus), modulus)
                for r in (0, 1) if ((a+b)*r+c) % 2 == 0]
    if a % 2 == 0:
        return []
    inverse = pow(a, -1, modulus)
    center = b//2*inverse % modulus
    target = (center**2-c*inverse) % modulus
    if target == 0:
        period = 2**((bits+1)//2)
        return [(-center % period, period)]
    if order(target) % 2:
        return []
    shift = order(target)//2
    digit = 2**shift
    q = bits-2*shift
    unit = target >> (2*shift)
    if (unit-1) % 2**min(3, q):
        return []
    if q <= 3:
        period = 2*digit
        return [((digit-center) % period, period)]
    # (1+4z)^2 = 1 + 8(z+2z^2), with odd derivative after scaling.
    rhs = (unit-1)//8
    z = simple(2, 1, -rhs, rhs % 2, 2**(q-3))
    period = digit*2**(q-1)
    root = digit*(1+4*z)
    return [((sign*root-center) % period, period) for sign in (-1, 1)]


def residual(start, step, count, branch, base, origin, stride, size, rows, stats):
    """Return parameter values surviving the short or full residual solve."""
    v, t, r = start
    u, y, dr = step
    scale = 2*base**2
    a = 3*(u//base)**2+4*(y//base)**2
    b, rem = divmod((12*v+6*branch-1)*u+(16*t+3)*y-stride*dr, scale)
    c, rem0 = divmod(first(v, branch)+second(t)-origin-stride*r, scale)
    assert rem == rem0 == (a+b) % 2 == c % 2 == 0
    bits = order(size//scale)
    if count == 1:
        return [0]
    stats["moving" if dr else "fixed"] += 1
    spare = order(stride//base)
    valid = dr and spare+order(dr) < order(4*base)
    threshold = 2*spare+2*order(rows)+2
    if valid:
        assert a and order(a) <= 2*(spare+order(dr))+4
        bits = min(bits, threshold)
    runs = progressions(a, b, c, bits)
    assert len(runs) <= 2
    kept = [j for lo, period in runs for j in range(lo, count, period)]
    if valid and bits == threshold:
        assert len(kept) <= 2
    stats["pure row"] += not a
    stats["two runs"] += len(runs) == 2
    return kept


def direct(left, right, origin, stride, rows, base, size):
    """Group the actual signed pairs by their affine residue, independently."""
    lookup = {}
    for t in right:
        lookup.setdefault((8*t*t+3*t) % (4*base**2), []).append(t)
    aff, full = set(), set()
    for branch, v_range in enumerate(left):
        for v, r in product(v_range, range(rows)):
            u = 2*v+branch
            start = u*(3*u-1)//2-origin-r*stride
            for t in lookup.get(-start % (4*base**2), ()):
                aff.add((branch, v, t, r))
                turn, rem = divmod(start+t*(8*t+3), size)
                if not rem:
                    full.add((branch, v, t, r, turn))
    return aff, full


WEIGHTS = (9, 12, 5)
WEDGES = (60, 45, 108)


def metric(a, b, weights=WEIGHTS):
    return sum(x*y*w for x, y, w in zip(a, b, weights))


def reduce_basis(basis, stats, change=None):
    """Exact LLL, using the norm on exterior squares for the second pivot."""
    basis = list(basis)
    swaps = 0
    while True:
        for i, j in ((1, 0), (2, 1), (2, 0)):
            u, v = basis[j], basis[i]
            weights = WEIGHTS
            if j:
                u, v = cross(basis[0], u), cross(basis[0], v)
                weights = WEDGES
            norm = metric(u, u, weights)
            inner = metric(u, v, weights)
            if 2*abs(inner) > norm:
                q = (2*inner+norm)//(2*norm)
                basis[i] = add(basis[i], -q, basis[j])
                if change is not None:
                    change[j] = add(change[j], q, change[i])
                    assert abs(q) <= 11
                    stats["size reductions"] += 1
        a, b, c = basis
        ab, ac = cross(a, b), cross(a, c)
        if 4*metric(b, b) < 3*metric(a, a):
            basis[0], basis[1] = b, a
            if change is not None:
                change[0], change[1] = change[1], change[0]
        elif 4*metric(ac, ac, WEDGES) < 3*metric(ab, ab, WEDGES):
            basis[1], basis[2] = c, b
            if change is not None:
                change[1], change[2] = change[2], change[1]
        else:
            return basis, swaps
        swaps += 1


def directions(basis):
    a, b, c = basis
    while True:
        if metric(a, a) > metric(b, b):
            a, b = b, a
        norm = metric(a, a)
        inner = metric(a, b)
        if 2*abs(inner) <= norm:
            break
        b = add(b, -((2*inner+norm)//(2*norm)), a)
    normal = cross(a, b)
    # A projection is a covector. Apply the inverse metric to the plane
    # normal before taking a second normal that annihilates the first row.
    orthogonal = tuple(x*w for x, w in zip(normal, WEDGES))
    second = cross(orthogonal, a)
    assert dot(second, a) == dot(second, orthogonal) == 0
    return a, b, c, second, normal


def rotate_raw(point):
    v, t, r = point
    return -47*v-16*t, 12*v-47*t, 49*r


def saturate(basis, change):
    """Replace one row by a multiple of 1/7 using a triangular dependence."""
    pivots = {}
    for i, row in enumerate(basis):
        reduced = row
        coefficients = tuple(int(i == j) for j in range(3))
        for column, (other, coordinates) in pivots.items():
            mult = -reduced[column]*pow(other[column], -1, 7) % 7
            reduced = add(reduced, mult, other)
            coefficients = add(coefficients, mult, coordinates)
        pivot = next((j for j in range(3) if reduced[j] % 7), None)
        if pivot is None:
            candidate = row
            for j in range(i):
                mult = (coefficients[j]+3) % 7-3
                candidate = add(candidate, mult, basis[j])
                change[j] = add(change[j], -mult, change[i])
            change[i] = tuple(7*x for x in change[i])
            assert all(x % 7 == 0 for x in candidate)
            basis[i] = tuple(x//7 for x in candidate)
            return
        pivots[pivot] = reduced, coefficients
    raise AssertionError("index already prime to seven")


def determinant(basis):
    return dot(cross(basis[0], basis[1]), basis[2])


def transpose(matrix):
    return list(zip(*matrix))


def multiply(a, b):
    columns = transpose(b)
    return [tuple(dot(row, col) for col in columns) for row in a]


def dual_rows(basis):
    return [cross(basis[i-2], basis[i-1]) for i in range(3)]


def scale(matrix, factor):
    return [tuple(x*factor for x in row) for row in matrix]


def gram(basis, weights):
    return [tuple(metric(a, b, weights) for b in basis) for a in basis]


def check_carries(old, new, change, point, updated, base, span, rows, stats):
    """Check the bounded-coefficient recurrences against independent wide products."""
    assert abs(determinant(change)) == 49**3
    adj = transpose(dual_rows(change))
    assert multiply(transpose(new), change) == transpose([rotate_raw(v) for v in old])
    # B' = D B V^{-1} with basis vectors regarded as columns.
    direct = gram(new, WEIGHTS)
    predicted = multiply(multiply(transpose(adj), gram(old, WEIGHTS)), adj)
    assert predicted == scale(direct, 49**4)
    exterior = gram(dual_rows(old), WEDGES)
    expected = gram(dual_rows(new), WEDGES)
    assert multiply(multiply(change, exterior), transpose(change)) == scale(expected, 49**2)
    reverse = [(-47, 16, 0), (-12, -47, 0), (0, 0, 49)]
    det = abs(determinant(old))*base**3

    def numerators(basis, offset):
        sign = 1 if determinant(basis) > 0 else -1
        matrix = scale(dual_rows(basis), sign*base**2)
        u, v, h = offset
        coords = (u*rows, v*rows, h*span*base)
        return matrix, tuple(dot(row, coords) % det for row in matrix)

    left, origin = numerators(old, point)
    right, result = numerators(new, updated)
    assert multiply(multiply(change, left), reverse) == scale(right, 49**2)
    for i in range(3):
        raw = dot(change[i], origin)
        shift = dot(right[i], (5*rows, -19*rows, 0))
        assert (raw+shift-49*result[i]) % det == 0
        stats["translation omissions"] += (raw-49*result[i]) % det != 0
    stats["carry checks"] += 1


def transport(basis, point, base, span, rows, stats):
    moved = [rotate_raw(row) for row in basis]
    change = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    initial = abs(determinant(basis))
    swaps = 0
    for j in range(6):
        assert abs(determinant(moved)) == initial*7**(6-j)
        saturate(moved, change)
        moved, count = reduce_basis(moved, stats, change)
        swaps += count
    assert abs(determinant(moved)) == initial
    assert swaps <= 171
    stats["max swaps"] = max(swaps, stats["max swaps"])
    stats["transports"] += 1
    # Undo the scales to solve a three by three system only modulo 49.
    spatial = [(a//rows*base, b//rows*base, c//span) for a, b, c in moved]
    inverse = pow(determinant(spatial), -1, 49)
    target = add(rotate_raw(point), 1, (5, -19, 0))
    for j in range(3):
        normal = cross(spatial[j-2], spatial[j-1])
        mult = -dot(target, normal)*inverse % 49
        target = add(target, mult, spatial[j])
    assert all(x % 49 == 0 for x in target)
    updated = tuple(x//49 % q for x, q in zip(target, (4*base**2, 4*base**2, 4*base)))
    check_carries(basis, moved, change, point, updated, base, span, rows, stats)
    return moved, updated, change


def orbit(base, origin, stride, rows, span, stats):
    modulus = 4*base
    precision = modulus*base
    root = invert(origin, precision)
    inverse = pow(16*root+3, -1, modulus)
    line = (1-6*base)*inverse % modulus
    slot = stride//base*inverse % modulus
    basis = [(rows, rows*line, 0), (0, rows*modulus, 0), (0, rows*slot, span)]
    basis, _ = reduce_basis(basis, None)
    point = (0, root, 0)
    for v, t in rotation(origin, base):
        # Independent oracle only. Transport itself uses neither lifted word.
        x, y = 12*v-1+6*base, 16*t+3
        inverse = pow(y, -1, modulus)
        slopes = -x*inverse % modulus, stride//base*inverse % modulus
        control = reduced_basis(slopes, modulus, (rows, rows, span))
        assert abs(determinant(control[:3])) == abs(determinant(basis))
        for a, b, c in basis:
            assert a % rows == b % rows == c % span == 0
            assert (b//rows-slopes[0]*(a//rows)-slopes[1]*(c//span)) % modulus == 0
        u, z, r = point
        assert (v-u) % base == (t-z) % base == 0
        assert (first(u, 0)+second(z)-origin-r*stride) % precision == 0
        yield point, directions(basis), v, t
        basis, point, _ = transport(basis, point, base, span, rows, stats)
    assert point[0] % base == 0


def panel(base, size, origin, stride, rows, left, right, span, stats):
    """Both branches use one kernel, reflecting the first real coordinate."""
    modulus = 4*base
    precision = modulus*base
    low = set()
    aff, full = set(), set()
    possible_parent = set()
    tag = parity = 0
    field = Field(4)
    inv_f = pow(size, -1, field.order)
    third = pow(3, -1, precision)
    for point, directions3, v0, t0 in orbit(base, origin, stride, rows, span, stats):
        assert v0 % base not in low
        low.add(v0 % base)
        x = 12*v0-1+6*base
        a, b, c, normal2, normal = directions3
        u0, z0, r0 = point
        stats["shared reductions"] += 1
        stats["bad reflections"] += (first(-v0, 1)+second(t0)-origin) % precision != 0
        for branch, values in enumerate(left):
            sign = 1-2*branch
            v = (sign*v0-branch*third) % precision
            assert invert(origin-first(v, branch), precision) == t0
            assert (12*v+6*branch-1+6*base-sign*x) % modulus == 0
            lo = (sign*u0-branch*third) % precision
            bottom = z0
            ends = [sign*(v-lo)*rows for v in (values.start, values.stop-1)]
            box = [(min(ends), max(ends)),
                   ((right.start-bottom)*rows, (right.stop-1-bottom)*rows),
                   (-r0*span*base, (rows-1-r0)*span*base)]
            # Project in the original signed coordinates. No low extraction.
            planes = projection(normal, tuple(x*base for x in c), (0, 0, 0), box)
            # Verify the independent first-plane test in inverse coordinates.
            # It may use the opposite normal or a different whole-period offset.
            global_box = [(min(sign*values.start, sign*(values.stop-1))*rows,
                           max(sign*values.start, sign*(values.stop-1))*rows),
                          (right.start*rows, (right.stop-1)*rows),
                          (0, (rows-1)*span*base)]
            shifted = ((u0+branch*third)*rows, z0*rows, r0*span*base)
            denominator = abs(determinant((a, b, c)))*base
            residue = dot(normal, shifted) % denominator
            endpoints = [(i*d, j*d) for d, (i, j) in zip(normal, global_box)]
            lower = sum(min(pair) for pair in endpoints)-residue
            upper = sum(max(pair) for pair in endpoints)-residue
            assert len(planes) == upper//denominator+(-lower)//denominator+1
            stats["first-plane checks"] += 1
            sides = [hi-low for low, hi in box]
            diameter2 = metric(sides, sides)
            det2 = Fr(540*modulus**2, span**4*rows**2)
            if 8*diameter2**3 < det2*(base*span*rows)**6:
                assert len(planes) <= 1
            stats["top misses"] += not planes
            stats["several planes"] += len(planes) > 1
            for plane in planes:
                anchor = tuple(x*base*plane for x in c)
                lines = projection(normal2, tuple(x*base for x in b), anchor, box)
                stats["clips"] += len(lines)
                stats["extra clips"] += max(0, len(lines)-1)
                if len(lines) > 1:
                    for vector in (a, b):
                        assert 3*(len(lines)-1)**2*metric(vector, vector)*base**2 <= 4*diameter2
                for line in lines:
                    intercept = add(anchor, line*base, b)
                    indices = clip(intercept, tuple(x*base for x in a), box)
                    if not indices:
                        stats["empty clips"] += 1
                        continue
                    point = add(intercept, indices[0]*base, a)
                    start = (lo+sign*(point[0]//rows), bottom+point[1]//rows,
                             r0+point[2]//(span*base))
                    step = sign*base*(a[0]//rows), base*(a[1]//rows), a[2]//span
                    count = len(indices)
                    # Materialize every affine triple only for the replay.
                    for j in range(count):
                        triple = (branch, *add(start, j, step))
                        assert triple not in aff
                        aff.add(triple)
                    for j in residual(start, step, count, branch, base, origin,
                                      stride, size, rows, stats):
                        stats["substitutions"] += 1
                        z, t, r = add(start, j, step)
                        value = first(z, branch)+second(t)-origin
                        turn, rem = divmod(value-stride*r, size)
                        if not rem:
                            full.add((branch, z, t, r, turn))
                            parity ^= 1
                            tag ^= field.power(2, inv_f*value)
    assert len(low) == base
    expected, exact = direct(left, right, origin, stride, rows, base, size)
    assert aff == expected, (base, rows, origin, stride, left, right,
                             sorted(aff-expected)[:2], sorted(expected-aff)[:2])
    assert full == exact, (base, rows, origin, stride, sorted(full ^ exact)[:2])
    parent, _ = direct(left, right, origin, stride, rows, base//2, size)
    possible_parent.update((e, v % (base//2)) for e, v, _, _ in parent)
    assert aff <= parent and all((e, v % (base//2)) in possible_parent for e, v, _, _ in aff)
    stats["children skipped"] += 2*(base-len(possible_parent))
    word = 0
    for *_, r, i in exact:
        word ^= field.power(2, inv_f*stride*r+i)
    assert (parity, tag) == (len(exact) % 2, word)
    stats["panels"] += 1
    stats["affine"] += len(aff)
    stats["hits"] += len(full)
    stats["negative turns"] += sum(i < 0 for *_, i in full)
    stats["zero turns"] += sum(i == 0 for *_, i in full)
    return full


def grids():
    rng = Random(161)
    stats = Counter()
    for p, rows, spare in product(range(3, 8), (2, 4, 8), (0, 1, 2, 4, 9)):
        base, size = 2**p, 2**(3*p+5)
        for planted in (False, True):
            span = 8 if planted else max(2, isqrt(base//(2*rows)))
            lengths = (base*span*7//10, base*span*6//10)
            x, y = (rng.randrange(-n, 0) for n in lengths)
            left = [range(x-e, x-e+lengths[0]) for e in (0, 1)]
            right = range(y, y+lengths[1])
            stride = (2*rng.randrange(1, 40)+1) << (p+spare)
            origin = rng.randrange(-size, 2*size)
            if planted:
                e, r, i = rng.randrange(2), rng.randrange(rows), rng.randrange(-1, 2)
                v, t = rng.choice(left[e]), rng.choice(right)
                origin = first(v, e)+second(t)-stride*r-i*size
            hits = panel(base, size, origin, stride, rows, left, right, span, stats)
            if planted:
                assert (e, v, t, r, i) in hits
    for key in ("fixed", "moving", "negative turns", "zero turns", "bad reflections",
                "top misses", "several planes", "empty clips", "pure row", "extra clips"):
        assert stats[key], key
    print("signed", dict(stats))


def guarded():
    stats = Counter()
    base, size, rows = 16, 4096, 2
    stride = 25*base
    limit = size-1
    first_list, second_list = unaries(limit)
    left = []
    for e in (0, 1):
        axis = [v for _, v, branch in first_list if e == branch]
        left.append(range(min(axis), max(axis)+1))
    ts = [t for _, t in second_list]
    right = range(min(ts), max(ts)+1)
    independent = positive(96*size+31)
    for origin in range(3*size//4, size-stride):
        if (96*(origin+size)+31) % 25 != 5:
            continue
        hits = panel(base, size, origin, stride, rows, left, right, 4, stats)
        assert all(turn == 0 for *_, turn in hits)
        for r in range(rows):
            assert sum(j == r for *_, j, _ in hits) == independent[96*(origin+stride*r)+31]
    assert stats["hits"] and stats["panels"]
    print("guarded", dict(stats))


def roots_check():
    stats = Counter()
    for bits in range(1, 10):
        modulus = 2**bits
        for a, b, c in product(range(-4, 5), repeat=3):
            runs = progressions(a, b, c, bits)
            actual = sorted(i for start, period in runs for i in range(start, modulus, period))
            expected = [i for i in range(modulus) if ((a*i+b)*i+c) % modulus == 0]
            assert len(runs) <= 2 and actual == expected
            stats["quadratics"] += 1
            stats["long runs"] += len(actual) >= 8
    for power in range(3, 11):
        rows = 2**power
        for spare in (0, 1, 3, 60):
            base = 2**(spare+20)
            jump = base << spare
            v, t = 0, 11
            origin = second(t)
            stride = jump*(2*(12*v-1)+16*t+3)+32*jump**2*(rows//4)
            size = 2*base**2 << (2*spare+2*power+6)
            kept = residual((v, t, 0), (2*jump, jump, 1), rows, 0, base,
                            origin, stride, size, rows, stats)
            assert kept == [0, rows//4]
            for j in (0, rows//4, rows//2):
                diff = first(v+2*jump*j, 0)+second(t+jump*j)-origin-j*stride
                assert diff % (size//32) == 0
                assert diff % (size//256) == 0
            assert diff % (size//16)
            stats["one-bit failures"] += 1
    # Four hits in two interlaced runs, testing the guard-band argument only.
    a, b, c = 507904, -491551, 30
    gap = 16384
    turns = []
    for k in range(-2*gap, 3*gap+1):
        turn, rem = divmod(a*k*k+b*k*gap+c*gap**2, gap**2)
        if not rem and -401408 <= turn <= 466940:
            assert 0 <= turn < 32767
            turns.append(turn)
    assert turns == [30, 0, 16383, 16415]
    assert sum(0 <= 7*k*k < 32767 for k in range(-100, 101)) > 100
    print("residual", dict(stats), "guard-band example", turns)


def difference_check():
    stats = Counter()
    for p in (4, 5, 6, 7):
        base = 2**p
        modulus = 4*base
        origin = -pow(3, -1, base) % base
        for branch in (0, 1):
            graph = [(12*v+6*branch-1, 16*invert(origin-first(v, branch), base)+3)
                     for v in range(base)]
            for a, c in product(range(-7, 8), repeat=2):
                if a == c == 0:
                    continue
                d = order((a | c))
                x, y = a >> d, c >> d
                counts = Counter(((u+6*base)*a+v*c) % modulus for u, v in graph)
                if x % 2:
                    assert set(counts.values()) == {2**d}
                    stats["regular"] += len(counts)
                else:
                    assert y % 2
                    for residue, count in counts.items():
                        q = residue >> d
                        assert q % 2
                        w = 4*y*y+3*x*x
                        small = base >> d
                        s = min(p-d, order(w+12*q*q))
                        assert count**2 <= 256**2 * 2**(2*d+s)
                        for u, v in graph:
                            if ((u+6*base)*a+v*c-residue) % modulus == 0:
                                assert ((w*u-3*x*q)**2+y*y*(w+12*q*q)) % small == 0
                                stats["exceptional squares"] += 1
    print("short differences", dict(stats))


def early_screen():
    """Look at all translates of the congruence for a partial anchor word."""
    stats = Counter()
    for bits in range(4, 10):
        modulus = 2**bits
        for span in (8, 16, 32, 64, 128, 256):
            if span//2 >= modulus:
                continue
            radius = 8*modulus//span
            for residue in (1, 3):
                exceptions = 0
                for slope in range(residue, modulus, 4):
                    # The shortest vector can be chosen with positive first coordinate.
                    short = any(a*a+min(slope*a % modulus, -slope*a % modulus)**2 < radius**2
                                for a in range(1, radius))
                    exceptions += short
                    positions = sorted(slope*j % modulus for j in range(span//2))
                    gaps = [b-a for a, b in zip(positions, positions[1:]+[positions[0]+modulus])]
                    holes = sum(max(0, gap-span//2) for gap in gaps)
                    if not short:
                        assert holes == 0
                        stats["certified"] += 1
                    stats["orientations"] += 1
                    stats["missing offsets"] += holes
                    stats["translates"] += modulus
                assert exceptions*span**2 <= 512*modulus*(modulus//4)
    assert stats["missing offsets"] and stats["certified"]
    print("early rejection", dict(stats))


def apply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def centered(point, basis):
    """Return the offset, shift and signed coordinate numerators in this basis."""
    det = determinant(basis)
    nums = apply(dual_rows(basis), point)
    shift = tuple((2*x+det)//(2*det) for x in nums)
    result = add(point, -1, apply(transpose(basis), shift))
    coords = apply(dual_rows(basis), result)
    assert all(2*abs(x) <= abs(det) for x in coords)
    return result, shift, coords


def polynomial(point, basis, branch, base, origin, stride):
    """Integral coefficients c, l, G for c + l.m + m^t G m."""
    x, t, r = point
    alpha = -1-4*branch
    scale = 2*base**2
    value = first((1-2*branch)*x, branch)+second(t)-origin-stride*r
    slope = [a*(12*x+alpha)+c*(16*t+3)-h*stride for a, c, h in basis]
    assert all(v % scale == 0 for v in [value, *slope])
    g = [tuple((3*a*i+4*c*j)//base**2 for i, j, _ in basis) for a, c, _ in basis]
    return value//scale, tuple(v//scale for v in slope), g


def pullback(poly, change, offset):
    """Substitute V^{-1}(49m+offset). Divide only by bounded odd constants."""
    c, linear, g = poly
    det = determinant(change)
    adj = transpose(dual_rows(change))
    u = scale(adj, 49)
    w = apply(adj, offset)
    gw = apply(g, w)
    constant = c*det**2+dot(linear, w)*det+dot(gw, w)
    gradient = tuple(x*det+2*y for x, y in zip(linear, gw))
    slopes = apply(transpose(u), gradient)
    gram_new = multiply(multiply(transpose(u), g), u)

    def divide(x):
        result, rest = divmod(x, det**2)
        assert not rest
        return result

    return (divide(constant), tuple(map(divide, slopes)),
            [tuple(map(divide, row)) for row in gram_new])


def center_step(point, old, new, change, branch, stats):
    """Move one centered representative with the new physical basis."""
    correction = (5+32*branch, -19-4*branch, 0)
    target = add(rotate_raw(point), 1, correction)
    det = determinant(new)
    inverse = pow(det, -1, 49)
    nums = apply(dual_rows(new), target)
    fix = tuple((-x*inverse+24) % 49-24 for x in nums)
    raw = add(target, 1, apply(transpose(new), fix))
    assert all(x % 49 == 0 for x in raw)
    updated, shift, _ = centered(tuple(x//49 for x in raw), new)
    carry = add(fix, -49, shift)
    # Independently reproduce the centering shift from the previous coordinates.
    prev = apply(dual_rows(old), point)
    predicted = apply(change, prev)
    if determinant(old) != det:
        predicted = tuple(-x for x in predicted)
    predicted = add(predicted, 1, apply(dual_rows(new), correction))
    assert predicted == nums
    assert shift == tuple((2*(x+u*det)+49*det)//(98*det) for x, u in zip(predicted, fix))
    stats["center updates"] += 1
    return updated, carry


def increments(point, poly, spatial, widths, axis=0):
    """Advance the polynomial and its gradient by additions along each axis."""
    if axis == 3:
        yield point, poly[0]
        return
    constant, linear, g = poly
    for sign in (1, -1):
        pos, value, gradient = point, constant, linear
        for i in range(widths[axis]+1):
            if i or sign == 1:
                yield from increments(pos, (value, gradient, g), spatial, widths, axis+1)
            pos = add(pos, sign, spatial[axis])
            value += sign*gradient[axis]+g[axis][axis]
            gradient = add(gradient, 2*sign, g[axis])


def linear_reader():
    rng = Random(162)
    stats = Counter()
    for p, rows, spare in product((3, 4, 5, 6), (2, 4), (0, 2)):
        base, span, size = 2**p, 2, 2**(3*p+5)
        width = base*span
        left = [range(-37*width//100+1, 37*width//100+1)]*2
        right = range(-32*width//100+1, 32*width//100+1)
        branch, r = rng.randrange(2), rng.randrange(rows)
        v, t = rng.choice(left[branch]), rng.choice(right)
        stride = (2*rng.randrange(13)+1) << (p+spare)
        origin = first(v, branch)+second(t)-stride*r-rng.randrange(-1, 2)*size
        middle = origin+stride*(rows//2)
        root = invert(middle, 4*base**2)
        inv = pow(16*root+3, -1, 4*base)
        line = (1-6*base)*inv % (4*base)
        slot = stride//base*inv % (4*base)
        basis, _ = reduce_basis([(rows, rows*line, 0), (0, 4*base*rows, 0),
                                 (0, slot*rows, span)], None)

        def physical_basis(reduced):
            return [(a//rows*base, c//rows*base, h//span) for a, c, h in reduced]

        spatial = physical_basis(basis)
        states = []
        for e in (0, 1):
            seed = e*pow(3, -1, 4*base**2), root, 0
            point, _, _ = centered(seed, spatial)
            states.append((point, polynomial(point, spatial, e, base, middle, stride)))
        aff, full = set(), set()
        for _ in range(base):
            # Extend each axis by additions, stopping before its first miss.
            widths = []
            for row, bound in zip(basis, (752, 582, 614)):
                square = 100**2*metric(row, row)
                limit = (bound*span*rows)**2
                value, delta, width = 0, square, 0
                while value+delta <= limit:
                    value += delta
                    delta += 2*square
                    width += 1
                widths.append(width)
            stats["classes"] += 1
            next_basis, _, change = transport(basis, states[0][0], base, span, rows, stats)
            next_spatial = physical_basis(next_basis)
            for e, (point, poly) in enumerate(states):
                for (x, t, h), value in increments(point, poly, spatial, widths):
                    stats["visits"] += 1
                    v, r = (1-2*e)*x, h+rows//2
                    diff = first(v, e)+second(t)-origin-stride*r
                    assert value*2*base**2 == diff
                    if v in left[e] and t in right and 0 <= r < rows:
                        assert diff % (4*base**2) == 0
                        assert (e, v, t, r) not in aff
                        aff.add((e, v, t, r))
                        if diff % size == 0:
                            turn = (value//(size//(2*base**2))+2**19) % 2**20-2**19
                            assert turn == diff//size
                            full.add((e, v, t, r, turn))
                updated, carry = center_step(point, spatial, next_spatial, change, e, stats)
                moved = pullback(poly, change, carry)
                assert moved == polynomial(updated, next_spatial, e, base, middle, stride)
                stats["offset omissions"] += moved[0] != poly[0]
                states[e] = updated, moved
            basis, spatial = next_basis, next_spatial
        assert (aff, full) == direct(left, right, origin, stride, rows, base, size)
        stats["panels"] += 1
        stats["affine"] += len(aff)
        stats["full"] += len(full)
    assert stats["offset omissions"] and stats["translation omissions"]
    print("addition reader", dict(stats))


def physical():
    k, m, b, p = H//2, H-59, 110_730_997, 110_730_937
    r, z, spare = 1024, k-20-p, b-p
    assert 2*z+10 == p-1 and spare == 60
    x, y = Fr(".744"), Fr(".644")
    cut = Fr(4*434174+1, 4*2**19)
    assert Fr(24, 36)*cut+Fr(1, 2**40) < x**2
    assert Fr(32, 64)*cut+Fr(1, 2**40) < y**2
    diameter2 = 9*x*x+12*y*y+5
    assert diameter2 < 15 and 8*diameter2**3 < 540*8**2
    assert Fr(24, 36)*cut > Fr(1, 4) and Fr(32, 64)*cut > Fr(1, 4)
    assert 9+p+2-64-2*z == -42
    assert p+2-64-spare == 110_730_815
    assert 3*p >= 2*(k-20)
    assert Fr(4, 3)**172 > 16*49**12
    # Bound the mean number of short signed directions per low class.
    pi = Fr(355, 113)
    # Ellipse area at h is pi*(20-5(h/R)^2)*Z^2/sqrt(108).
    disk = pi*(20+Fr(160*r, 3))/(8*r*Fr("10.392"))
    assert Fr("10.392")**2 < 108
    exceptional = 256*2*(Fr(220, 2**60)+Fr(14*46, 2**30))
    assert exceptional < Fr(".00031") and 46**2 > 2**(p-2*z)
    clips = 1+(disk+2*exceptional+Fr(1, 2**40))/4
    assert clips < Fr("1.51")
    radius = Fr("1.94")
    assert 9*Fr(".373")**2+12*Fr(".323")**2+Fr(5, 4) < radius**2
    caps = Fr("7.52"), Fr("5.82"), Fr("6.14")
    for cap, ratio in zip(caps, (Fr("3.75"), Fr("2.25"), Fr("2.5"))):
        assert 4*radius**2*ratio <= cap**2
    assert caps[0]**2+caps[2]**2 < Fr("9.72")**2
    assert (caps[0]*caps[1]*caps[2])**2 < 16**2*540
    assert Fr("2.236")**2 < 5

    def census(length, factor):
        area = pi*(length**2+4*r*length**3/(3*Fr("2.236")))/(8*r*Fr("10.392"))
        high = 256*factor*(Fr(110*factor, 2**60)+Fr(14*46, 2**30))
        return area+(length/Fr("2.236")+Fr(1, 2*r))*high+Fr(1, 2**40)

    visits = 3+2*census(Fr("9.72"), 4)
    assert visits < 45
    assert 1+census(22, 16) < 241 and 1+census(44, 16) < 1921
    print("addition reader visits/T below", float(visits))
    error = p+1-Fr(p+1, 128)+100+10-p
    assert error < -864_900
    assert x*y/8+Fr(1, 2**40) < Fr(".06")
    assert x*y/2+Fr(1, 2**40) < Fr(".24")
    assert m-2*p-1 == 110_730_906 and 2*spare+22 == 142
    assert 2*b+23 < m and b+23 < 178_011_480
    assert 3*(k-p)+47-178_011_516 == -11_915_020
    assert k+3*(k-p)+51-178_011_516-178_011_480 == -23_830_076
    print("physical", "diameter squared", float(diameter2), "clips/T below", float(clips),
          "nonempty/T main upper", float(x*y/8), "parent main upper", float(x*y/2))


if __name__ == "__main__":
    physical()
    roots_check()
    difference_check()
    early_screen()
    grids()
    guarded()
    linear_reader()
