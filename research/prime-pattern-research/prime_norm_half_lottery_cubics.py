"""Exact small signed-chart checks for the shared cubic and higher powers."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, floor, gcd, isqrt
from random import Random

from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

from prime_norm_half_lottery_runs import (
    H, chart, det, first, forecast, gauss, inner, invert, perpendiculars, second,
)
from structure import primes_through


CTX = fmpz_mpoly_ctx.get(("x", "y", "i"))
X, Y, I = CTX.gens()
TURNS = (-1, 0, 17, 32766, 32767)
SMALL = (-1, 0, 1)


def signed_chart(v, e, base, origin, radius):
    """Check the doubled polynomial directly in the original coordinates."""
    v0 = v % base
    widths, center, u, c, (h, k, a, mix, d) = chart(v0, e, base, origin, radius)
    t0 = invert(origin-first(v0, e), base)
    slope = -(12*v0+6*e-1+6*base)*pow(16*t0+3, -1, 4*base) % (4*base)
    check, w = gauss((1, slope), (0, 4*base))
    assert check == u and abs(det(u, w)) == 4*base
    assert gcd(a, 2*mix, d) == 1
    linear = 2*h-a, 2*k-d
    q = 2*c+linear[0]*X+linear[1]*Y+a*X**2+2*mix*X*Y+d*Y**2
    vx = center[0]+base*(u[0]*X+w[0]*Y)
    tx = center[1]+base*(u[1]*X+w[1]*Y)
    assert first(vx, e)+second(tx)-origin == 2*base**2*q
    return widths, (vx, tx), q, (*linear, a, 2*mix, d)


def rank(x, y, u, v, w):
    h, k, l = u-x*x, v-x*y, w-y*y
    if h*l != k*k:
        return 2
    return int(bool(h or k or l))


def solutions(multiplier, target, modulus):
    """Number of even residues times multiplier equal to target."""
    common = gcd(2*multiplier, modulus)
    return 0 if target % common else common//2


def controls(coeff, modulus, rng):
    l, n, a, b, d = coeff
    residues = range(0, modulus, 2)
    count = len(residues)
    shuffled = [list(residues), list(residues)]
    for perm in shuffled:
        rng.shuffle(perm)
    for x in (-2, -1, 0, 1, 2):
        hist = Counter(x*c % modulus for c in residues)
        assert all(hist[z] == solutions(x, z, modulus) for z in range(modulus))

    tails = Counter(((a*h+b*j+d*k) % modulus, (a*j+b*k+d*g) % modulus)
                    for h, j, k, g in product(SMALL, repeat=4))
    grouped, raw = Counter(), Counter()
    anchors = set()
    independent = permuted = true = 0
    for x, y, u, v, w in product(SMALL, repeat=5):
        defect = rank(x, y, u, v, w)
        f = l*x+n*y+a*u+b*v+d*w
        if f % 2:
            continue
        c = -f % modulus
        left, right = l*u+n*v, l*v+n*w
        grouped[defect] += tails[(x*f-left) % modulus, (y*f-right) % modulus]
        p1, p2 = (perm[c//2] for perm in shuffled)
        for h, j, k, g in product(SMALL, repeat=4):
            f1, f2 = left+a*h+b*j+d*k, right+a*j+b*k+d*g
            independent += solutions(x, -f1, modulus)*solutions(y, -f2, modulus)
            permuted += (f1+x*p1) % modulus == (f2+y*p2) % modulus == 0
            if (f1+x*c) % modulus or (f2+y*c) % modulus:
                continue
            raw[defect] += 1
            anchors.add(c)
            true += (u, v, w, h, j, k, g) == (x*x, x*y, y*y, x**3, x*x*y, x*y*y, y**3)
    assert raw == grouped and true == 9
    return (*[raw[i] for i in range(3)], len(anchors), independent, permuted)


def cubic_counts():
    rng = Random(165)
    for base in (8, 16, 32):
        charts = [signed_chart(rng.randrange(base), e, base, 31*base-1, 32*base**2)
                  for e in (0, 1)]
        for modulus in (8, 32, 128, 512):
            data = [controls(c[-1], modulus, rng) for c in charts]
            r0, r1, r2, covered, independent, shuffled = map(sum, zip(*data))
            count = modulus//2
            print("cubic", base, modulus, "ranks", r0, r1, r2, "coverage", covered,
                  "mean", (r0+r1+r2)/(2*count), "independent", independent/(2*count**3),
                  "shuffle", shuffled/(2*count), "additive", 3**9/modulus**3)
        # Noncollinear signed solutions give exact formal moments of rank two.
        z = 2*base
        disc = 1+12*z*z
        origin = 31*(disc**2-1)//96
        points = [(-z*z, 9*z*z//4)]
        points.extend((z*z-3*j*z//2, -9*z*z//4-j*z//2) for j in (-1, 1))
        assert all(first(v, 0)+second(t) == origin for v, t in points)
        assert all(v % base == t % base == 0 for v, t in points)
        widths, coords, q, _ = signed_chart(0, 0, base, origin, 64*z*z)
        indices = [locate(coords, point) for point in points]
        assert all(3*abs(i) <= w for pair in indices for i, w in zip(pair, widths))

        def moment(poly):
            v0, v1, v2 = [int(poly(x, y, 0)) for x, y in indices]
            return v1+v2-v0

        assert rank(*(moment(poly) for poly in (X, Y, X*X, X*Y, Y*Y))) == 2
        assert all(moment(poly) == 0 for poly in (q, X*q, Y*q))
        print("exact rank two", base, origin, widths, indices)


def dimensions(r):
    t = r//2
    dim = comb(r+2, 2)
    weight = comb(r+2, 3)
    saving = t*(t+1)*(4*t+(5 if r % 2 else -1))//6
    return dim, weight, saving


def cutoff(k, r, bonus64=0):
    """Strict determinant certificate with log2(3) rounded down to 1.58."""
    dim, weight, saving = dimensions(r)
    overhead = dim*(dim-1+2*(dim-1).bit_length())
    cost = 100*overhead+4*((200*k-4158)*weight-(200*k-6000)*saving)
    slope = 400*(3*weight-2*saving)
    cost = 64*cost-400*bonus64
    slope *= 64
    bits = cost//slope+1
    assert slope*(bits-1) <= cost < slope*bits
    return bits


def physical():
    k = H//2
    assert 3**50 > 2**79
    best = min((cutoff(k, r), r) for r in range(2, 65537))
    assert best == (83_055_040, 17934)
    # Lower bound on the continuous threshold at all degrees.
    assert 182254**2 < 100*332_165_404 and 75*182254 > 10*1_366_883
    assert 2**21 < 3**16 and 65536*1001 < 25000*2700
    assert 32767*8 > 9*25000 and 2**21*8 > 3*81*257
    print("first minimum", best)
    for r in (2, 3, 4, 5, 6, 8, 12, 16, 32, best[1], 18224, 65536):
        s = cutoff(k, r)
        dim, weight, saving = dimensions(r)
        assert (2*weight-4*saving)*(r+1) >= 3*weight
        exponent = 2*k-60-2*s
        unscaled = (r//2)*exponent+1
        scaled = unscaled+r*(k-20-s)+1
        per_slot = Fraction(k, 2)+Fraction(k, 4*r+2)+Fraction(1, 2)
        per_slot += Fraction((2*r).bit_length(), 2*r)
        print("r,D,s,calls,GB raw/scaled,old b", r, dim, s, s+11,
              dim**2*unscaled/8e9, dim**2*scaled/8e9, int(per_slot)+1)
    for depth in (110_731_001, k-401):
        forecast(depth)


def integral_generators(q, modulus, degree):
    """Build every allowed shift and the smaller triangular subgroup."""
    t = degree//2
    pivot_x = int(q.to_dict()[2, 0, 0]) % 2
    terms = [(a, n-a, 0) for n in range(degree+1) for a in range(n+1)]
    if not pivot_x:
        terms = [(b, a, 0) for a, b, _ in terms]
    generators, triangular = [], []
    for j in range(t+1):
        poly = modulus**(t-j)*q**j
        for a, b, _ in terms[:comb(degree-2*j+2, 2)]:
            data = (poly*X**a*Y**b).to_dict()
            generators.append([int(data.get(term, 0)) for term in terms])
            if j == 0 or (a if pivot_x else b) < 2:
                triangular.append(generators[-1])
    return terms, generators, triangular


def reduce_all(q, modulus, widths, degree):
    t = degree//2
    dim, weight, saving = dimensions(degree)
    assert saving == sum(comb(degree-2*j+2, 2) for j in range(1, t+1))
    h1, h2 = widths
    assert h1 >= h2 > 0
    terms, generators, triangular = integral_generators(q, modulus, degree)
    scale = [h1**a*h2**b for a, b, _ in terms]
    basis = fmpz_mat(generators).hnf().tolist()
    assert all(not any(row) for row in basis[dim:])
    check = fmpz_mat(triangular).hnf().tolist()
    assert check[:dim] == basis[:dim]
    weighted = fmpz_mat([[v*s for v, s in zip(row, scale)] for row in basis[:dim]])
    assert abs(int(weighted.det())) == modulus**(t*dim-saving)*(h1*h2)**weight
    row = weighted.lll().tolist()[0]
    assert 0 < sum(map(abs, row)) < modulus**t
    assert all(v % s == 0 for v, s in zip(row, scale))
    return CTX.from_dict({term: v//s for term, v, s in zip(terms, row, scale)})


def locate(coords, point):
    vx, tx = coords
    start = (int(vx(0, 0, 0)), int(tx(0, 0, 0)))
    u, w = [(int(vx(x, y, 0))-start[0], int(tx(x, y, 0))-start[1])
            for x, y in ((1, 0), (0, 1))]
    z = (point[0]-start[0], point[1]-start[1])
    a, b = det(z, w), det(u, z)
    assert a % det(u, w) == b % det(u, w) == 0
    return a//det(u, w), b//det(u, w)


def univariate(poly, axis):
    data = poly.to_dict()
    assert all(sum(key) == key[axis] for key in data)
    return fmpz_poly([int(data.get(tuple(j if i == axis else 0 for i in range(3)), 0))
                      for j in range(1+max((k[axis] for k in data), default=0))])


def common_eliminant(p, q, modulus):
    raw = p.resultant(q-modulus*I, "y")
    assert raw and raw.degrees()[0] <= 2*p.total_degree()
    assert raw.degrees()[2] <= p.total_degree()
    by_x = {}
    for (a, b, j), value in raw.to_dict().items():
        assert not b
        by_x.setdefault(a, {})[0, 0, j] = value
    content = CTX.constant(0)
    for data in by_x.values():
        content = content.gcd(CTX.from_dict(data))
    clean, rem = divmod(raw, content)
    assert not rem
    return raw, clean


def recover(p, q, modulus, turn, clean, widths):
    """Cross-check the parameter specialization with direct maximal division."""
    target = q-turn*modulus
    quotient, multiplicity = p, 0
    while True:
        smaller, rem = divmod(quotient, target)
        if rem:
            break
        multiplicity += 1
        quotient = smaller
    direct = quotient.resultant(target, "y")
    specialized = clean.subs({"i": turn})
    assert direct and specialized
    assert direct*specialized.leading_coefficient() == specialized*direct.leading_coefficient()
    roots = set()
    for x, _ in univariate(specialized, 0).roots():
        if abs(x) > widths[0]:
            continue
        for y, _ in univariate(target.subs({"x": int(x)}), 1).roots():
            if abs(y) <= widths[1]:
                assert quotient(int(x), int(y), 0) == 0
                roots.add((int(x), int(y)))
    return roots, multiplicity


def exhaustive(coords, widths, origin, size, e):
    hits = {turn: set() for turn in TURNS}
    for x, y in product(*(range(-h, h+1) for h in widths)):
        v, t = (int(poly(x, y, 0)) for poly in coords)
        index, rem = divmod(first(v, e)+second(t)-origin, size)
        if not rem and index in hits:
            hits[index].add((x, y))
    return hits


def replay(widths, coords, q, size, base, point, turn, degrees, brute, stats):
    modulus = size//(2*base**2)
    assert modulus > 1 and modulus & (modulus-1) == 0
    stats["odd x square" if q.to_dict()[2, 0, 0] % 2 else "even x square"] += 1
    if point:
        x, y = locate(coords, point)
        assert q(x, y, 0) == turn*modulus and abs(x) <= widths[0] and abs(y) <= widths[1]
        gradient = [abs(int(q.derivative(var)(x, y, 0)))*h for var, h in zip(("x", "y"), widths)]
        assert max(gradient) >= 2**19*modulus
    for degree in degrees:
        p = reduce_all(q, modulus, widths, degree)
        raw, clean = common_eliminant(p, q, modulus)
        stats["reductions"] += 1
        for index in TURNS:
            roots, mult = recover(p, q, modulus, index, clean, widths)
            assert bool(raw.subs({"i": index})) == (mult == 0)
            stats["specializations"] += 1
            stats["natural factors"] += mult
            if brute is not None:
                assert roots == brute[index]
            if point and index == turn:
                assert (x, y) in roots
                stats["planted"] += 1
                if degree == 3:
                    other = 0 if turn else 17
                    extra = p*(q-turn*modulus)**2*(q-other*modulus)
                    before, after = common_eliminant(extra, q, modulus)
                    assert not before.subs({"i": turn}) and not before.subs({"i": other})
                    found, count = recover(extra, q, modulus, turn, after, widths)
                    assert found == roots and count == mult+2
                    assert recover(extra, q, modulus, other, after, widths)[0] == recover(
                        p, q, modulus, other, clean, widths)[0]
                    stats["repeated factors"] += 1


def small_panels():
    rng = Random(165)
    stats = Counter()
    for k, e, turn in product((124, 130, 136), (0, 1), TURNS):
        size, radius, base = 2**(2*k-59), 2**(k-20), 2**cutoff(k, 2)
        target = (401408+turn)*size+size//32
        v = rng.randrange(-isqrt(target//9), isqrt(target//9))
        t = isqrt((target-first(v, e))//8)*rng.choice((-1, 1))
        origin = first(v, e)+second(t)-turn*size
        for shift in (0, 4*base**2*rng.randrange(1, 256)):
            anchor = origin+shift
            widths, coords, q, _ = signed_chart(v, e, base, anchor, radius)
            if widths[1] == 0:
                stats["thin"] += 1
                continue
            brute = exhaustive(coords, widths, anchor, size, e)
            stats["enumerated pairs"] += (2*widths[0]+1)*(2*widths[1]+1)
            stats["empty"] += not any(brute.values())
            replay(widths, coords, q, size, base, None if shift else (v, t), turn,
                   range(2, 6), brute, stats)
    assert all(stats[key] for key in ("odd x square", "even x square", "empty", "planted"))
    print("signed panels", dict(stats))


def legal_panels():
    rng = Random(165)
    stats = Counter()
    rows, n, period = 1024, 32767, 2**25-1
    for p in (251, 501):
        m, d = 3*p-30, p+64
        k, b = (m+59)//2, d-4
        size, unit, radius = 2**m, 2**b, 2**(k-20)
        base = 2**cutoff(k, 3)
        start = 401408*size+(2**(d-5)-1)//3
        initial = n*size*pow(unit, -1, period) % period
        initial += period*(1-initial % 2)
        count = 2**(m-b-4)
        cut = (401408+n-1)*size+size//4-1
        for e, row, turn in product((0, 1), (0, rows-1), TURNS):
            stride = unit*(initial+2*period*rng.randrange(count//2**36))
            v = isqrt((start+stride*row+turn*size+size//32)//6)
            t = invert(start-first(v, e), unit)
            origin = first(v, e)+second(t)-turn*size
            anchor, rem = divmod(origin-start-stride*row, unit)
            assert not rem and 0 <= anchor < count
            assert (96*origin+31) % 2**(d+1) == 2**d-1
            assert stride % period == n*size % period
            widths, coords, q, _ = signed_chart(v, e, base, origin, radius)
            assert widths[1] and 4*(v*v+t*t) < radius**2
            replay(widths, coords, q, size, base, (v, t), turn, [3], None, stats)
            clipped = max(first(v, e), second(t)) <= cut
            assert (clipped and 0 <= turn < n) == (turn in (0, 17, n-1))
            stats["core" if clipped and 0 <= turn < n else "off-core"] += 1
    print("scaled packets", dict(stats))


def turn_denominator(j):
    return 2**(j//2+j//4+j//8)*3**(j//3)


def refined_grid():
    # Loop over degrees with running sums of log(h!) and the turn divisors.
    bounds = {name: [[], []] for name in ("free", "turns")}
    log3 = (3**64).bit_length()-1
    for side in (0, 1):
        logfact = fact_sum = free = divisors = moment = 0
        for r in range(1, 65537):
            logfact += (r**64).bit_length()-1+side
            fact_sum += logfact
            free += fact_sum
            if r < 2:
                continue
            if r % 2 == 0:
                j = r//2
                value = 64*(j//2+j//4+j//8)+(log3+side)*(j//3)
                divisors += value
                moment += j*value
            turns = (2*r+1)*divisors-4*moment
            for name, bonus in (("free", free), ("turns", free+turns)):
                if name == "turns" and r*24 > 2**19:
                    continue
                bounds[name][side].append((cutoff(H//2, r, bonus), r))
    for name, (lo, hi) in bounds.items():
        best, first = min(lo)
        assert best == min(hi)[0] == 83_055_034
        print("refined", name, best, first, dimensions(first)[0],
              "last", max(r for s, r in lo if s == best), "optimistic", min(hi))


def free_coordinate(q, degree):
    """Make the pivot coefficient a unit at every small prime, by CRT."""
    shift, step = 0, 1
    for p in primes_through(degree):
        for _ in range(p):
            leading = int(q(1, shift, 0)+q(-1, -shift, 0)-2*q(0, 0, 0))//2
            if leading % p:
                break
            shift += step
        else:
            raise AssertionError("no primitive direction")
        step *= p
    return Y-shift*X, shift


def refined_generators(q, modulus, degree, use_turns, plant):
    """Use a common denominator, and add the integral monomial subgroup."""
    t = degree//2
    dim = comb(degree+2, 2)
    denom = factorial(degree)*(turn_denominator(t) if use_turns else 1)
    free, shift = free_coordinate(q, degree)
    terms = [(a, h-a, 0) for h in range(degree+1) for a in range(h+1)]
    rows = [[denom*modulus**t*int(i == j) for i in range(dim)] for j in range(dim)]
    divisor = 1
    turns = CTX.constant(1)
    for j in range(t+1):
        if j:
            factor = q-(j-1)*modulus if use_turns else q
            turns *= factor
        div = turn_denominator(j) if use_turns else 1
        if plant:
            x, y, i = plant
            residual = turns
            m = 0
            while True:
                quotient, rem = divmod(residual, q-i*modulus)
                if rem:
                    break
                m += 1
                residual = quotient
            value = int(residual(x, y, 0))
            assert value*24**m % (div*modulus**(j-m)) == 0
        falling = CTX.constant(1)
        for h in range(degree-2*j+1):
            if h:
                falling *= free-(h-1)
            scale = factorial(h)*div
            part = (denom//scale)*modulus**(t-j)*turns*falling
            for power in range(min(1, degree-2*j-h)+1):
                data = (part*X**power).to_dict()
                rows.append([int(data.get(term, 0)) for term in terms])
                divisor *= scale
    assert len(rows) == 2*dim
    return terms, rows, denom, divisor, shift


def refined_row(q, modulus, widths, degree, use_turns, plant):
    t = degree//2
    dim, weight, saving = dimensions(degree)
    terms, rows, denom, divisor, shift = refined_generators(q, modulus, degree, use_turns, plant)
    basis = fmpz_mat(rows).hnf().tolist()[:dim]
    h1, h2 = widths
    scale = [h1**a*h2**b for a, b, _ in terms]
    weighted = fmpz_mat([[v*s for v, s in zip(row, scale)] for row in basis])
    expected = denom**dim*modulus**(t*dim-saving)*(h1*h2)**weight
    assert abs(int(weighted.det()))*divisor == expected
    row = weighted.lll().tolist()[0]
    assert 0 < sum(map(abs, row)) < denom*modulus**t
    assert all(v % s == 0 for v, s in zip(row, scale))
    poly = CTX.from_dict({term: v//s for term, v, s in zip(terms, row, scale)})
    return poly, shift


def refined_panels():
    rng, stats = Random(165), Counter()
    k = 124
    base, size, radius = 2**cutoff(k, 2), 2**(2*k-59), 2**(k-20)
    modulus = size//(2*base**2)
    for e, turn in product((0, 1), (0, 17)):
        target = (401408+turn)*size+size//32
        v = rng.randrange(-isqrt(target//9), isqrt(target//9))
        t = isqrt((target-first(v, e))//8)*rng.choice((-1, 1))
        for offset in (0, 4*base**2):
            origin = first(v, e)+second(t)-turn*size+offset
            widths, coords, q, _ = signed_chart(v, e, base, origin, radius)
            brute = exhaustive(coords, widths, origin, size, e)
            assert bool(brute[turn]) == (offset == 0)
            plant = None if offset else (*locate(coords, (v, t)), turn)
            if plant:
                # The integer-valued square of a consecutive pair loses two
                # powers of two when its repeated zero is removed.
                root = q-turn*modulus
                numerator = (root*(root-modulus))**2
                quotient, rem = divmod(numerator, root**2)
                assert not rem and quotient(*plant) == modulus**2
                assert int(quotient(*plant)) % (4*modulus**2)
                stats["division losses"] += 1
            for degree, use_turns in product((4, 6), (False, True)):
                poly, shear = refined_row(q, modulus, widths, degree, use_turns, plant)
                stats["odd shear" if shear % 2 else "even shear"] += 1
                raw, clean = common_eliminant(poly, q, modulus)
                for i in (0, 17):
                    found, mult = recover(poly, q, modulus, i, clean, widths)
                    assert found == brute[i] and bool(raw.subs({"i": i})) == (mult == 0)
                    stats["specializations"] += 1
                if plant:
                    extra = poly*(q-turn*modulus)**2
                    raw, clean = common_eliminant(extra, q, modulus)
                    assert not raw.subs({"i": turn})
                    assert recover(extra, q, modulus, turn, clean, widths)[0] == brute[turn]
                    stats["repeated factors"] += 1
    assert stats["odd shear"] and stats["even shear"]
    print("refined panels", dict(stats))


def moment_solution(rows, weights, target, mod, degree, measure=None):
    """Solve each next-degree constraint by rounding along orthogonal rows."""
    dim = len(weights)
    descending = fmpz_mat([row[::-1] for row in rows]).hnf().tolist()
    basis = [list(map(int, row[::-1])) for row in descending[:dim][::-1]]
    assert basis[0][0] == mod and not any(basis[0][1:])
    moments = [1]
    total = Fraction(0)
    for d in range(1, degree+1):
        start, stop = len(moments), comb(d+2, 2)
        group = basis[start:stop]
        scale = weights[start:stop]
        matrix = fmpz_mat([[v*h for v, h in zip(row[start:stop], scale)] for row in group])
        reduced, transform = matrix.lll(transform=True)
        block = [list(map(int, row)) for row in reduced.tolist()]
        offsets = [inner(row, target)-inner(row[:start], moments) for row in group]
        side = [inner(row, offsets) for row in transform.tolist()]
        desired = [Fraction(0)]*len(group)
        if measure:
            mass, stencils, terms = measure
            desired = [expectation(mass, terms[j])/weights[j] for j in range(start, stop)]
        point = desired.copy()
        for row, value, (orth, length) in zip(block, side, perpendiculars(block)):
            gap = int(value)-inner(row, point)
            residual = gap-mod*floor(gap/mod+Fraction(1, 2))
            point = [v+residual*u/length for v, u in zip(point, orth)]
        delta = [v-u for v, u in zip(point, desired)]
        total += inner(delta, delta)
        if measure:
            for amount, stencil in zip(delta, stencils[start:stop]):
                assert abs(amount) <= Fraction(3, 4*36**d)
                for site, value in stencil.items():
                    mass[site] += amount*value
        for value, width in zip(point, scale):
            actual = value*width
            assert actual.denominator == 1
            moments.append(int(actual))
    assert all((inner(row, moments)-inner(row, target)) % mod == 0 for row in rows)
    if measure:
        assert moments == [expectation(mass, term) for term in terms]
    else:
        assert total == sum(Fraction(z, w)**2 for z, w in zip(moments[1:], weights[1:]))
    return total


def empty_origin(size, base):
    # An inert prime occurs to exponent one in each of five norm labels.
    value, step = 401408*size+base-1, base
    for turn, p in zip(TURNS, (5, 11, 17, 23, 29)):
        assert pow(-3, (p-1)//2, p) == p-1
        diff = p-31-96*(value+turn*size)
        value += step*(diff*pow(96*step, -1, p*p) % (p*p))
        step *= p*p
    assert 401408*size <= value < 401408*size+size//8
    assert all((96*(value+i*size)+31) % (p*p) == p
               for i, p in zip(TURNS, (5, 11, 17, 23, 29)))
    return value


def covering():
    rng, stats, maxima = Random(165), Counter(), Counter()
    for gap, rate, cap in ((13, Fraction(20, 3), Fraction(1, 20)),
                           (20, Fraction(9, 2), Fraction(1, 8))):
        assert ((1-2/rate**2)**-2-1)/2 < cap
        cases = [(r, "integral") for r in (2, 3, 4, 6)] if gap == 13 else [
            (r, name) for r in (4, 6) for name in ("free", "turns")]
        for k, e in product((72, 84), (0, 1)):
            base, size = 2**(k//2-gap), 2**(2*k-59)
            origin = empty_origin(size, base)
            modulus = size//(2*base**2)
            widths, _, q, _ = signed_chart(rng.randrange(base), e, base, origin, 2**(k-20))
            stats["excluded chart turns"] += len(TURNS)
            for degree, name in cases:
                if name == "integral":
                    terms, rows, _ = integral_generators(q, modulus, degree)
                    denom = 1
                else:
                    terms, rows, denom, _, _ = refined_generators(
                        q, modulus, degree, name == "turns", None)
                mod = denom*modulus**(degree//2)
                weights = [widths[0]**a*widths[1]**b for a, b, _ in terms]
                for target in ([0]*len(terms), [rng.randrange(mod) for _ in terms]):
                    norm = moment_solution(rows, weights, target, mod, degree)
                    assert norm < cap
                    stats[name] += 1
                    stats["generator checks"] += len(rows)
                    maxima[name] = max(maxima[name], float(norm))
    print("independent moments", dict(stats), "max squared length", dict(maxima))


def differences(order, width):
    if order == 0:
        return [(0, Fraction(1))]
    step = 2*width//order
    factor = Fraction(width**order, step**order*factorial(order))
    return [(-width+k*step, (-1)**(order-k)*comb(order, k)*factor)
            for k in range(order+1)]


def expectation(mass, term):
    a, b, _ = term
    return sum(q*x**a*y**b for (x, y), q in mass.items())


def reserve_mass(terms, widths):
    """Put positive mass at every correction site before any rounding."""
    mass, stencils = Counter(), [{}]
    h1, h2 = widths
    for i, j, _ in terms[1:]:
        stencil = {(x, y): a*b for (x, a), (y, b) in
                   product(differences(i, h1), differences(j, h2))}
        assert all(abs(x) <= h1 and abs(y) <= h2 for x, y in stencil)
        for a, b, _ in terms:
            if a+b <= i+j:
                want = h1**i*h2**j if (a, b) == (i, j) else 0
                assert expectation(stencil, (a, b, 0)) == want
        assert sum(map(abs, stencil.values())) <= 6**(i+j)
        for site, q in stencil.items():
            mass[site] += Fraction(3, 4*36**(i+j))*abs(q)
        stencils.append(stencil)
    reserved = sum(mass.values())
    assert reserved < Fraction(2, 5)
    for site in mass:
        mass[site] += (1-reserved)/len(mass)
    return mass, stencils, reserved


def convex_hull():
    rng = Random(165)
    k = 72
    base, size = 2**(k//2-22), 2**(2*k-59)
    origin, radius = empty_origin(size, base), 2**(k-20)
    modulus = size//(2*base**2)
    for e in (0, 1):
        widths, _, q, _ = signed_chart(rng.randrange(base), e, base, origin, radius)
        for degree, name in ((3, "integral"), (4, "free"), (4, "turns")):
            if name == "integral":
                terms, rows, _ = integral_generators(q, modulus, degree)
                denom = 1
            else:
                terms, rows, denom, _, _ = refined_generators(
                    q, modulus, degree, name == "turns", None)
            mod = denom*modulus**(degree//2)
            weights = [widths[0]**a*widths[1]**b for a, b, _ in terms]
            mass, stencils, reserved = reserve_mass(terms, widths)
            moment_solution(rows, weights, [0]*len(terms), mod, degree, (mass, stencils, terms))
            assert sum(mass.values()) == 1 and min(mass.values()) > 0
            moments = [expectation(mass, term) for term in terms]
            assert all(z.denominator == 1 for z in moments)
            assert all(inner(row, moments) % mod == 0 for row in rows)
            defect = rank(*(int(moments[terms.index((a, b, 0))])
                            for a, b in ((1, 0), (0, 1), (2, 0), (1, 1), (0, 2))))
            assert defect == 2
            print("hull", e, name, "sites", len(mass), "reserve", float(reserved),
                  "rank", defect, "constraints", len(rows))


def hit_basis(q, modulus, degree):
    """Dyadic denominators only. The pivot is odd, with two simple parity roots."""
    swap = not int(q.to_dict()[2, 0, 0]) % 2
    pivot, free = (Y, X) if swap else (X, Y)
    terms = [(a, n-a, 0) for n in range(degree+1) for a in range(n+1)]
    mod = modulus**(degree//2)*(factorial(degree) & -factorial(degree))
    rows = []
    turns = CTX.constant(1)
    for j in range(degree//2+1):
        if j:
            turns *= q-(j-1)*modulus
        falling = CTX.constant(1)
        for h in range(degree-2*j+1):
            if h:
                falling *= free-(h-1)
            denom = factorial(j)*factorial(h)
            scale = mod//(modulus**j*(denom & -denom))
            for power in range(min(1, degree-2*j-h)+1):
                data = (scale*turns*falling*pivot**power).to_dict()
                rows.append([int(data.get(term, 0)) for term in terms])
    assert len(rows) == len(terms)
    pivots = {}
    for y, w, parity in product(range(degree+1), range(degree+1), (0, 1)):
        x, step = parity, 2
        while step < 2*mod:
            args = (y, x, 0) if swap else (x, y, 0)
            if (int(q(*args))-modulus*w) % (2*step):
                x += step
            step *= 2
        vx, vy = (y, x) if swap else (x, y)
        assert (int(q(vx, vy, 0))-modulus*w) % (2*mod) == 0
        points = [vx**a*vy**b for a, b, _ in terms]
        word = 0
        for idx, row in enumerate(rows):
            val, rem = divmod(inner(row, points), mod)
            assert not rem
            word |= (val % 2) << idx
        while word:
            key = word.bit_length()
            if key not in pivots:
                pivots[key] = word
                break
            word ^= pivots[key]
    assert len(pivots) == len(terms)
    rows.extend([mod*int(i == j) for i in range(len(terms))] for j in range(len(terms)))
    return terms, rows, mod, swap


def all_dyadic():
    rng = Random(165)
    k = 72
    base, size = 2**(k//2-22), 2**(2*k-59)
    origin = empty_origin(size, base)
    modulus = size//(2*base**2)
    for e, want_swap in product((0, 1), (False, True)):
        for _ in range(64):
            widths, _, q, _ = signed_chart(rng.randrange(base), e, base, origin, 2**(k-20))
            if (int(q.to_dict()[2, 0, 0]) % 2 == 0) == want_swap:
                break
        else:
            raise AssertionError("missing pivot orientation")
        for degree in (3, 6):
            terms, rows, mod, swap = hit_basis(q, modulus, degree)
            weights = [widths[0]**a*widths[1]**b for a, b, _ in terms]
            mass, stencils, reserved = reserve_mass(terms, widths)
            moment_solution(rows, weights, [0]*len(terms), mod, degree, (mass, stencils, terms))
            assert sum(mass.values()) == 1 and min(mass.values()) > 0
            print("dyadic", e, degree, "swap", swap, "rank", len(terms),
                  "sites", len(mass), "reserve", float(reserved))


if __name__ == "__main__":
    physical()
    cubic_counts()
    small_panels()
    legal_panels()
    refined_grid()
    refined_panels()
    covering()
    convex_hull()
    all_dyadic()
