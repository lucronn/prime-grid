"""Mixed-modulus block enumeration and the cost of ignoring quadratic dependence."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, gcd, isqrt, lcm, prod

from flint import fmpz_mat

from prime_norm_half_batch import clip, positive_count
from prime_norm_half_jump import address, first, second
from prime_norm_half_lottery_runs import det, gauss, inner, monomials, perpendiculars, widths_for
from prime_norm_half_rounds import L, U, WHEEL
from prime_norm_prefix import H, LOSS
from prime_norm_window_batch import spatial, valuation


def mixed_basis(coefficients, modulus, widths):
    """An integer kernel and a lift for the gcd, even if no coefficient is a unit."""
    column = fmpz_mat([[x] for x in (*coefficients, modulus)])
    hnf, transform = column.hnf(transform=True)
    common = int(hnf[0, 0])
    assert common == gcd(modulus, *coefficients)
    rows = transform.tolist()
    scale = lcm(*widths)
    factors = [scale//n for n in widths]
    scaled = [[int(x)*d for x, d in zip(row, factors)] for row in rows]
    reduced = fmpz_mat(scaled[1:]).lll()
    assert abs(int(reduced.det())) == (modulus//common)*prod(factors)
    basis = [tuple(map(int, row)) for row in reduced.tolist()]
    return common, scale, factors, scaled[0], basis, perpendiculars(basis)


def sphere(data, target, stats, audit=False):
    """Visit every coset member in the closed scaled ball, counting partial nodes."""
    common, scale, factors, lift, basis, gram = data
    if target % common:
        stats["incompatible"] += 1
        return

    charged = defaultdict(set)

    def descend(i, point, budget):
        stats["nodes"] += 1
        if audit:
            extension = point
            for j in range(i, -1, -1):
                vector, norm = gram[j]
                shift = inner(extension, vector)/norm
                step = -int((shift+F(1, 2))//1)
                extension = tuple(v+step*w for v, w in zip(extension, basis[j]))
            assert extension not in charged[i]
            charged[i].add(extension)
        if i < 0:
            assert all(v % d == 0 for v, d in zip(point, factors))
            yield tuple(v//d for v, d in zip(point, factors))
            return
        vector, norm = gram[i]
        shift = inner(point, vector)/norm
        num, den = shift.numerator, shift.denominator
        bound = isqrt(int(budget*den**2/norm))
        lo = -((bound+num)//den)
        hi = (bound-num)//den
        stats["empty"] += hi < lo
        stats["branch"] += lo < hi
        for index in range(lo, hi+1):
            child = tuple(v+index*w for v, w in zip(point, basis[i]))
            yield from descend(i-1, child, budget-norm*(index+shift)**2)

    origin = tuple(v*(target//common) for v in lift)
    dimension = len(basis)
    yield from descend(dimension-1, origin, F(dimension*scale**2))
    for group in charged.values():
        if len(group) > 1:
            # LLL bounds squared lengths when completing an earlier branch.
            expanded = dimension*(2**dimension-1)
            assert all(inner(v, v) <= expanded*scale**2 for v in group)
            stats["beyond sphere"] += sum(inner(v, v) > dimension*scale**2 for v in group)
            stats["charged"] += len(group)


def small_spheres():
    stats = Counter()
    unit_box = [z for z in product(range(-2, 3), repeat=5) if inner(z, z) <= 5]
    for modulus, coeff in ((6, (2, 3, 0, 2, 3)), (12, (4, 6, 8, 2, 0)),
                           (15, (-3, 5, -6, 5, 0)), (24, (0,)*5),
                           (35, (7, 5, 10, 14, 0)), (60, (6, -15, 4, 10, 12)),
                           (512, (207, -191, 73, 18, 99))):
        data = mixed_basis(coeff, modulus, (1,)*5)
        expected = defaultdict(set)
        for z in unit_box:
            expected[inner(z, coeff) % modulus].add(z)
        targets = range(modulus) if modulus < 100 else (0, 1, 42, 169, 250, 381)
        for target in targets:
            before = stats["nodes"]
            found = list(sphere(data, target, stats, audit=True))
            assert len(set(found)) == len(found)
            assert set(found) == expected[target]
            nodes = stats["nodes"]-before
            stats["extra nodes"] += nodes > 6+5*len(found)
            stats["targets"] += 1
            stats["solutions"] += len(found)
            stats["unit failures"] += bool(found) and all(gcd(x, modulus) > 1 for x in coeff)
            stats["small radius losses"] += any(inner(z, z) == 5 for z in found)
    z = monomials(-1, -1)
    assert z == (-1, -1, 1, 1, 1) and inner(z, z) == 5
    assert all(stats[key] for key in ("incompatible", "unit failures", "small radius losses",
                                      "beyond sphere"))
    print("cosets", dict(stats))


def conics():
    stats = Counter()
    for p in (5, 7, 11, 13, 17, 19, 23, 31, 37):
        inert = p % 3 == 2
        for q in (p, p*p) if inert or p == 7 else (p,):
            counts = Counter((4*x*x+3*y*y) % q for x, y in product(range(q), repeat=2))
            for t in range(q):
                if q == p:
                    if inert:
                        expected = p+1 if t else 1
                    else:
                        expected = p-1 if t else 2*p-1
                        stats["split exceptions"] += counts[t] > p
                elif inert:
                    expected = p*(p+1) if t % p else (0 if t else q)
                else:
                    expected = p*(p-1) if t % p else (2*p*(p-1) if t else 3*q-2*p)
                    stats["square control"] += counts[t] > 2*q
                assert counts[t] == expected
                stats["targets"] += 1
    assert stats["split exceptions"] and stats["square control"]
    print("conics", dict(stats))


def triangular():
    stats = Counter()
    for b, sign in product(range(8), (-1, 1)):
        u, v = (1, b), (1, b+sign*32)
        assert det(u, v) == sign*32
        a = u[0]**2+12*u[1]**2
        c = u[0]*v[0]+12*u[1]*v[1]
        for d in (1, 7, 13, 91):
            dy = gcd(d, a)
            dx = d//dy
            assert gcd(c, dy) == 1 and gcd(a, dx) == 1
            for nx, ny in product(range(1, 12), range(1, 13)):
                counts = Counter((a*i+c*j) % d for i in range(-3, nx-3)
                                 for j in range(-5, ny-5))
                upper = ((nx+dx-1)//dx)*((ny+dy-1)//dy)
                lower = (nx//dx)*(ny//dy)
                assert max(counts.values()) <= upper
                assert min(counts.values()) >= lower and (not lower or len(counts) == d)
                stats["residues"] += d
                stats["mixed pivot"] += 1 < dy < d
                stats["uniform losses"] += max(counts.values())*d > nx*ny
                stats["sharp"] += max(counts.values()) == upper
    assert stats["mixed pivot"] and stats["uniform losses"]
    print("triangular", dict(stats))


def common_residue():
    wheel = 3*25*7*11*13
    stats = Counter()
    for fixed, s in product((105, 525), (3, 4)):
        c0 = next(c for c in range(1, 2*fixed, 2)
                  if (512*c-1) % 3 == 1 and (512*c-1) % 7 == 3
                  and (512*c-1) % (5 if fixed == 105 else 25) == 2)
        size, words = 1 << s, 128
        low = 4*size**2
        jump = 32*wheel*words
        anchors = [c0+2*fixed*r for r in range(wheel//fixed)
                   if gcd(512*(c0+2*fixed*r)-1, wheel) == 1]
        assert len(anchors) == (600 if fixed == 105 else 120)
        histogram = Counter()
        supports = defaultdict(set)
        for c in anchors:
            origin = (512*c-32)//32
            for a in range(words):
                value = origin+32*wheel*a
                histogram[c, value % low] += 1
                supports[value % low].add((value//low) % (jump//low))
                stats["draws"] += 1
        assert set(histogram.values()) == {words*32//low}
        expected = len(anchors)*words*32//low
        assert {len(values) for values in supports.values()} == {expected}
        assert sum(map(len, supports.values())) == len(anchors)*words
        stats["fibers"] += len(supports)
        stats["lost independence"] += len(anchors) > 1 and expected**2 > expected*words*32//low
    print("common residue", dict(stats))


def complete_periods():
    """Compare a whole lift-period histogram to the product of local norm counts."""
    stats = Counter()
    for factors in ((3, 5, 7), (3, 25, 7), (3, 11, 13)):
        wheel = prod(factors)
        for s, h in ((2, 3), (3, 5)):
            size = 1 << s
            low = 1
            y = address(-1, low, s)
            modulus = wheel << h
            period = modulus//size
            start = -period//3
            lifts = range(start, start+period)
            row = Counter(first(low+size*i) % modulus for i in lifts)
            col = Counter(second(y+size*i) % modulus for i in lifts)
            direct = Counter()
            for x, nx in row.items():
                for z, nz in col.items():
                    direct[(x+z) % modulus] += nx*nz
            local = {q: Counter((4*i*i+3*j*j) % q for i, j in product(range(q), repeat=2))
                     for q in factors if q != 3}
            for j in range(period):
                target = -1+size*j
                label = 32*target+31
                at_three = 3*sum(first(r) % 3 == target % 3 for r in range(3))
                expected = (1 << (h-s))*at_three*prod(counts[label % q]
                                                     for q, counts in local.items())
                assert expected == direct[target % modulus]
                stats["targets"] += 1
                stats["unit lower"] += target % 3 == 0 and gcd(label, wheel) == 1
                stats["zero fibers"] += not expected
                stats["mean failures"] += expected != period
            assert sum(direct.values()) == period**2
    print("complete periods", dict(stats))
    assert stats["unit lower"] and stats["zero fibers"] and stats["mean failures"]


def chart(low, s, target, radius):
    size = 1 << s
    y = address(target, low, s)
    inverse = pow(48*y+9, -1, 4*size)
    slope = -(4*low+1+2*size)*inverse % (4*size)
    offset = ((target-first(low)-second(y))//size)*inverse % (4*size)
    a, b = gauss((1, slope), (0, 4*size))
    area = det(a, b)
    assert abs(area) == 4*size
    widths = tuple(isqrt(4*radius**2//(3*size**2*inner(row, row))) for row in (a, b))
    origin = low, y+size*offset
    t = (2*det(origin, b)+size*area)//(2*size*area)
    u = (2*det(a, origin)+size*area)//(2*size*area)
    center = tuple(v-size*(t*x+u*z) for v, x, z in zip(origin, a, b))
    steps = tuple(tuple(size*x for x in row) for row in (a, b))
    assert abs(2*det(center, b)) <= size*abs(area)
    assert abs(2*det(a, center)) <= size*abs(area)
    return center, steps, widths


def point_at(center, steps, x, y):
    return tuple(v+x*i+y*j for v, i, j in zip(center, *steps))


def polynomial(center, steps, target, size):
    def residual(x, y):
        r, t = point_at(center, steps, x, y)
        value, rem = divmod(first(r)+second(t)-target, 4*size*size)
        assert not rem
        return value

    constant = residual(0, 0)
    a, b = residual(1, 0)-constant, residual(0, 1)-constant
    coeff = (a, b, residual(2, 0)-2*a-constant, residual(1, 1)-a-b-constant,
             residual(0, 2)-2*b-constant)
    u, v = steps
    cross = (u[0]*v[0]+12*u[1]*v[1])//size**2
    assert coeff[3] == cross
    assert all(coeff[i] == (w[0]**2+12*w[1]**2)//size**2
               for i, w in ((2, u), (4, v)))
    return constant, coeff


def blocks(s, radius, origin, jump, count, stats):
    size = 1 << s
    modulus = jump//(4*size**2)
    assert jump == modulus*4*size**2
    box = [(-radius//4, radius//4-1), (-radius//8, radius//8-1)]
    found = set()
    for low in range(size):
        center, steps, widths = chart(low, s, origin, radius)
        constant, coeff = polynomial(center, steps, origin, size)
        if widths[1]:
            stats["thick"] += 1
            limits = widths_for(*widths)
            data = mixed_basis(coeff, modulus, limits)
            indices = []
            for z in sphere(data, -constant, stats):
                assert (constant+inner(z, coeff)) % modulus == 0
                stats["relaxed"] += 1
                if z != monomials(z[0], z[1]):
                    stats["dependent rejects"] += 1
                    continue
                indices.append(z[:2])
        else:
            stats["thin"] += 1
            step = (*steps[0], 1)
            valid = clip((*center, 0), step, [*box, (-widths[0], widths[0])])
            if len(valid) <= 1:
                indices = [(t, 0) for t in valid]
            else:
                dr, ds = steps[0]
                aa = 2*dr**2+24*ds**2
                bb = (4*center[0]+1)*dr+(48*center[1]+9)*ds
                cc = constant*(4*size**2)
                indices = [(t, 0) for t in spatial(aa, bb, cc, s, valuation(jump), valid, stats)]
                stats["thin solves"] += 1
        for x, y in indices:
            r, t = point_at(center, steps, x, y)
            if not all(lo <= u <= hi for u, (lo, hi) in zip((r, t), box)):
                continue
            turn, rem = divmod(first(r)+second(t)-origin, jump)
            if not rem and 0 <= turn < count:
                assert (r, t, turn) not in found
                found.add((r, t, turn))
                stats["negative"] += min(x, y) < 0
                stats["high turns"] += turn > 0
    return found


def replay_blocks():
    stats = Counter()
    for s, radius in ((3, 32), (3, 64), (4, 64), (4, 128), (4, 256)):
        size = 1 << s
        direct = defaultdict(set)
        for r, t in product(range(-radius//4, radius//4), range(-radius//8, radius//8)):
            direct[first(r)+second(t)].add((r, t))
        limit = min(first(radius//4), second(radius//8))-1
        for wheel in (1, 3, 15, 75):
            jump = 4*size**2*32*wheel
            for x, y, shift in ((-1, 2, 0), (3, -1, 1), (0, 0, 2), (2, 0, 0),
                                (-radius//4, radius//8-1, 1), (radius//4-1, -radius//8, 3)):
                origin = first(x)+second(y)-jump*shift
                found = blocks(s, radius, origin, jump, 4, stats)
                expected = set()
                for i in range(4):
                    value = origin+i*jump
                    points = direct[value]
                    expected.update((r, t, i) for r, t in points)
                    if 0 <= value <= limit and value % 3 == 0:
                        assert len(points) == positive_count(32*value+31)
                        stats["positive"] += 1
                assert found == expected and (x, y, shift) in found
                stats["panels"] += 1
                stats["exact hits"] += len(found)
    print("blocks", dict(stats))
    assert all(stats[key] for key in ("positive", "negative", "high turns", "thick", "thin solves",
                                      "dependent rejects"))


def unroll():
    """Compare thick-box tuples and independent spatial/error reconstruction."""
    stats = Counter()
    for wheel in (1, 3, 5, 7, 15, 21, 25):
        s, h, radius, words = 3, 4, 64, 32
        size, step = 1 << s, wheel << h
        jump, base = words*step, -1
        for low in (0, 2, 5):
            y = address(base, low, s)
            charts = [chart(low, s, base+a*step, radius) for a in range(words)]
            _, steps, widths = charts[0]
            if not widths[1]:
                continue
            limits = widths_for(*widths)
            u, v = steps
            area = det(u, v)
            terms = [polynomial(c, z, base+a*step, size) for a, (c, z, _) in enumerate(charts)]
            direct = set()
            for anchor, (constant, coefficients) in enumerate(terms):
                for z in product(*(range(-w, w+1) for w in limits)):
                    if (constant+inner(coefficients, z)) % (jump//(4*size**2)) == 0:
                        direct.add((anchor, z))
                        stats["false lifted"] += z != monomials(*z[:2])
            # Recover the unique low anchor from a physical point and its three errors.
            reverse = set()
            a, b, c = terms[0][1][2:]
            points = {point_at(center, steps, i, j) for center, _, _ in charts
                      for i in range(-widths[0], widths[0]+1)
                      for j in range(-widths[1], widths[1]+1)}
            for r, t in points:
                assert r % size == low and t % size == y
                for errors in product(*(range(-2*w, 2*w+1) for w in limits[2:])):
                    value = first(r)+second(t)-base+4*size**2*inner((a, b, c), errors)
                    index, rem = divmod(value, step)
                    if rem:
                        continue
                    anchor = index % words
                    center = charts[anchor][0]
                    displacement = r-center[0], t-center[1]
                    i, ri = divmod(det(displacement, v), area)
                    j, rj = divmod(det(u, displacement), area)
                    assert ri == rj == 0
                    z = tuple(x+d for x, d in zip(monomials(i, j), (0, 0, *errors)))
                    if all(abs(x) <= bound for x, bound in zip(z, limits)):
                        assert (anchor, z) not in reverse
                        reverse.add((anchor, z))
            assert direct == reverse
            stats["tuples"] += len(reverse)
            stats["charts"] += 1
    print("unrolled", dict(stats))
    assert stats["false lifted"] and stats["charts"] >= 7


def translated_kernels():
    stats = Counter()
    for a, b in ((1, 1), (2, 1), (2, 2), (3, 1), (4, 1), (5, 1)):
        widths = widths_for(a, b)
        small = list(product(*(range(u//2+1) for u in widths)))
        for modulus, coeff in ((2, (1, 0, 1, 0, 1)), (6, (2, 3, 0, 2, 3)),
                               (11, (7, -5, 3, 1, 2)), (15, (0,)*5)):
            groups = defaultdict(list)
            for z in small:
                groups[inner(z, coeff) % modulus].append(z)
            largest = max(groups.values(), key=len)
            shifts = [tuple(x-y for x, y in zip(z, largest[0])) for z in largest]
            assert len(shifts)*modulus >= len(small)
            stats["ties"] += sum(len(v) == len(largest) for v in groups.values()) > 1
            for x, y in product(range(-(a//2), a//2+1), range(-(b//2), b//2+1)):
                center = monomials(x, y)
                hits = set()
                for delta in shifts:
                    z = tuple(v+d for v, d in zip(center, delta))
                    assert all(abs(v) <= u for v, u in zip(z, widths))
                    assert inner(delta, coeff) % modulus == 0
                    hits.add(z)
                assert len(hits) == len(shifts)
                stats["translations"] += len(hits)
            outside = monomials(a, b)
            stats["edge failures"] += any(any(abs(v+d) > u for v, d, u in zip(outside, delta, widths))
                                           for delta in shifts)
    assert stats["edge failures"] and stats["ties"]
    print("translated kernel", dict(stats))


def prefix_controls():
    stats = Counter()
    for s, radius, wheel in product((2, 3), (16, 32, 64), (1, 3, 5)):
        size, step, words = 1 << s, (2 << s)*wheel, 64
        masks = [0]*words
        for r, t in product(range(-radius//4, radius//4), range(-radius//8, radius//8)):
            a, rem = divmod(first(r)+second(t)+1, step)
            if not rem:
                masks[a % words] |= 1 << (r % size)
        for period in (1, 2*size):
            for low in range(period):
                panel = masks[low::period]
                frequencies = [sum((m >> i) & 1 for m in panel) for i in range(size)]
                for menu in range(1 << size):
                    credit = sum(bool(m & menu) for m in panel)
                    assert credit <= menu.bit_count()*max(frequencies)
                    stats["menus"] += 1
                stats["high word advantage"] += sum(map(bool, panel)) > max(frequencies)
                stats["panels"] += 1
    for p in (5, 7, 11, 13, 17, 19):
        for slope, pos in product(range(p+1), range(p)):
            if slope == p:
                points = [(pos, t) for t in range(p)]
            else:
                points = [(t, (pos+slope*t) % p) for t in range(p)]
            counts = Counter((4*x*x+3*y*y) % p for x, y in points)
            assert all(counts[k] <= 2 for k in range(1, p))
            stats["unit tests"] += p-1
            stats["zero control"] += counts[0] > 2
    assert stats["zero control"] and stats["high word advantage"]
    print("prefix and local lines", dict(stats))


def adaptive_bounds():
    k, h, s0 = H//2, 110944625, 99657852
    assert 6*k-10*90598041-68 == 90598042
    assert 6*k-10*90598050-68 > 90597850
    assert 4+42+55+3*s0-2*k+1 < -33000000
    for cost, extra in ((55, 12), (65, 2)):
        assert 4+cost+extra+90597850-90598051+1 <= -129
    assert 6*k-10*(93500000-1)-68 > 60000000
    wheel_bits = k-111817598-463
    assert wheel_bits-6577169-20*2**19 > 25846401
    for s in (93500000, s0):
        # l >= (2k-34-3s)/2 - 3. The linear upper grows at rate 17/40.
        ell = (2*k-34-3*s)//2-2
        exponent = k-h-407-s+25-19*ell//20
        print("affine order cut, subset bits, log2 probability upper", s, ell, exponent)
        assert exponent <= -60285580
    assert 40*(k-h-408-s0+26)-19*(2*k-34-3*s0-6) < -40*60285578
    assert 60000000+4+27-60285578 < -285500


def physical():
    k, h = H//2, 110944625
    s, previous = 3*k//5, 3*(k-16)//5
    assert 5*s == 3*k
    assert (s, previous) == (99657852, 99657842)
    assert 2*s+2 > 111817598 and s < h
    log_width = 2*k-34-3*s
    assert log_width == 33219250 and log_width > 2**24+100
    assert 65**2 < 2**13 and 209**2*365 < 2**24
    assert F(9, 10)*F(1732, 1000)/12 > F(1, 8)
    assert 2*(F("30.865")/3+1) < 32
    assert 2*F(".09")*3/F("30.865") > F(1, 64)
    assert F(31, 32)**2/16 > F(1, 32)
    fixed = 13+24-4+5-8*17+85+6*k-10*s
    lower = -5-6-6-9-8*17+83+6*k-10*s
    random = 18+10-4*34+87+6*k-10*s
    dyadic = 18+4*log_width-(h+k+378-2*s-2)
    assert (fixed, lower, random) == (-13, -79, -21)
    assert lower+10*(s-previous) == 21
    assert lower+10*9 > 9+1
    for width in range(1, 128):
        assert 2*ceil(F(1, 2)+F(width+1, 4))-2 <= width
        assert 4*(2*(width**2//6)+1) >= width**2
    for width in range(12, 1024):
        assert 4*(2*(width//6)+1) >= width
    assert 27**5 < 3**4*2**18
    print("log2 tuples fixed upper, lower, random upper, dyadic upper", fixed, lower, random, dyadic)
    print("original cut, lower, per-label rank-four cut", previous, lower+10*(s-previous), previous+2)
    print("first dyadic cut at margin 13", s+ceil(F(dyadic+13, 10)))
    thin = 4*s-2*k+42
    chunks = k-h-411+4
    print("thin, extra chunks, root cuts", thin, chunks, s)
    assert thin < s-33000000 and chunks < s-44000000
    assert (k-17)-s-(k-461-s) == 444
    eta = F(35, 8)*WHEEL
    assert 105/eta < 2**10 and (1-eta/2)**768 < F(1, 2**81)
    proposal = 55151328
    draws = 15*(k+378)
    print("packed bytes, fixed, random expected and cap", ceil(F(draws, 8)),
          ceil((draws+proposal*2/eta)/8), ceil(F(draws+proposal*768, 8)))
    count = 2**22
    beta = F("30.865")/(83048000*F(".69314718"))
    bound = prod(count-j for j in range(4))*beta**4*(1+F(1, 2**700))
    chance = (count*U/L-bound/comb(12, 3))*4/39
    gross = 1-(1-chance)**15-LOSS-15*count*F("8.4e-9")/L
    for work, trials in ((fixed, 0), (random, 768)):
        net = gross-F(1, 2**(-work))-F(1, 2**81)*bool(trials)
        assert net-F(".002") > F(".50")
        print("net, with reader debit", float(net), float(net-F(".002")))
        for price in (F(".001"), 0):
            left = (365-75)*86400-10800-22*15-trials*20-4*15*count*F(".001")
            left -= 2*(553440983*F(".0066899224")+774689161*price)
            print("seconds left", float(left))


if __name__ == "__main__":
    small_spheres()
    conics()
    triangular()
    common_residue()
    complete_periods()
    replay_blocks()
    unroll()
    translated_kernels()
    prefix_controls()
    adaptive_bounds()
    physical()
