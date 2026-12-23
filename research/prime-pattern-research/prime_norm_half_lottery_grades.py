"""Exact checks for conditioned signed charts and their harmonic coefficient lattices."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import comb, factorial, gcd, lcm, prod
from random import Random

from flint import arb, ctx, fmpq, fmpq_mat, fmpz_mat

from prime_norm_half_lottery_cubics import CTX, X, Y, univariate
from prime_norm_half_lottery_lines import coefficients, direct
from prime_norm_half_lottery_triples import simple_chart
from prime_norm_half_lottery_turns import (
    H, endpoint_checks, first, invert, legendre, second, shifted_crt, valuation,
)


def mul(z, w):
    a, b = z
    c, d = w
    return a*c-3*b*d, a*d+b*c


def det(z, w):
    return z[0]*w[1]-z[1]*w[0]


def power(z, n):
    result = (1, 0)
    while n:
        if n % 2:
            result = mul(result, z)
        n //= 2
        z = mul(z, z)
    return result


def smooth(n):
    return 2**valuation(n, 2)*3**valuation(n, 3)


def top(base, slope, j, binomial):
    # Row i corresponds to x^i y^(j-i), scaled by j! for binomial products.
    rows = []
    for i in range(j+1):
        a, b = power((-2*slope, -1), j-i)
        scale = (8*base)**i
        if binomial:
            scale *= comb(j, i)
        rows.append([a*scale, b*scale])
    return fmpz_mat(rows)


def addresses(beta, j, base, e, origin):
    """Invert one short coefficient directly to a residue class of low coordinates."""
    bits = base.bit_length()-1
    content = valuation(gcd(*beta), 2)
    a = min(bits, content+valuation(j, 2))
    step = base >> a

    def matches(v, scale):
        _, slope, _ = simple_chart(v, e, base, origin)
        return det(beta, power((2*slope, 1), j)) % scale == 0

    v = 0
    precision = 8 << a
    if not matches(v, precision):
        return range(0)
    for i in range(bits-a):
        precision *= 2
        if not matches(v, precision):
            v += 1 << i
        assert matches(v, precision)
    return range(v, base, step)


def lattice_checks():
    rng, stats = Random(169), Counter()
    for bits, e in product(range(1, 9), (0, 1)):
        base = 2**bits
        origin = 401408*2**24+rng.randrange(2**20)
        slopes = [simple_chart(v, e, base, origin)[1] for v in range(base)]
        assert len(set(slopes)) == base and len({z % 4 for z in slopes}) == 1
        for j in range(1, 14):
            powers = [power((2*z, 1), j) for z in slopes]
            for v, z in enumerate(slopes):
                for binomial in (False, True):
                    h = top(base, z, j, binomial).hnf()
                    index = 8*base*(smooth(j) if binomial else 1)
                    assert h[0, 0]*h[1, 1] == index
                    stats["indices"] += 1
                w = (v+rng.randrange(1, base)) % base
                assert valuation(det(powers[v], powers[w]), 2) == 3+valuation(v-w, 2)+valuation(j, 2)
                stats["valuations"] += 1
            for beta in ((1, 0), (0, 1), (2, 1), (4, -2), (16, 8), (8*base, 0),
                         (rng.randrange(1, 32), rng.randrange(-32, 33)),
                         tuple(x % (8*base) for x in rng.choice(powers))):
                found = [v for v, z in enumerate(powers) if det(beta, z) % (8*base) == 0]
                assert list(addresses(beta, j, base, e, origin)) == found
                stats["inversions"] += 1
                stats["members"] += len(found)
    print("coefficient checks", dict(stats))


def reduced(pair):
    u, w = pair
    while True:
        norm = u[0]**2+3*u[1]**2
        if w[0]**2+3*w[1]**2 < norm:
            u, w = w, u
            continue
        dot = u[0]*w[0]+3*u[1]*w[1]
        if 2*abs(dot) <= norm:
            return u, w
        q = (2*dot+norm)//(2*norm)
        w = w[0]-q*u[0], w[1]-q*u[1]


def empty_chart(e, s):
    size, unit, base = 2**723, 2**311, 2**s
    start = 401408*size+(unit//2-1)//3
    residue = (e-start-2*size)*pow(unit, -1, 45) % 45
    period = 45
    holes = (11, 17, 23, 29, 41)
    for i, q in enumerate(holes):
        target = (q-31-96*(start+i*size))*pow(96*unit, -1, q*q)
        residue, period = shifted_crt(residue, period, target, q*q)
    assert 0 <= residue < size//(16*unit)
    origin = start+residue*unit
    for i, q in enumerate(holes):
        assert (96*(origin+i*size)+31) % (q*q) == q and q % 3 == 2
    low = 32*base**2
    t = invert(origin-e, low)
    t, _ = shifted_crt(t, low, 0, 45)
    slope = -(6*e-1+6*base)*pow(16*t+3, -1, 4*base) % (4*base)
    coeff = list(coefficients((0, t), (1, slope), (0, 4*base), e, base, origin))
    coeff[-1] -= size//base**2
    assert coeff[-1] % factorial(6) == 0
    return base, t, slope, coeff, 96*(origin+2*size)+31


def next_harmonic(poly, linear):
    result = {}
    for (a, b), z in poly.items():
        for (i, j), w in linear.items():
            c, d = mul(z, w)
            u, v = result.get((a+i, b+j), (0, 0))
            result[a+i, b+j] = u+c, v+d
    return result


def witness(e, s):
    base, t, slope, coeff, label = empty_chart(e, s)
    a, b, cross, d, l, c = coeff
    linear = {(0, 0): (12*e-2, 16*t+3), (1, 0): (24*base, 16*base*slope),
              (0, 1): (0, 64*base**2)}
    harmonic = {(0, 0): (1, 0)}
    moments = {(0, 0): 1}
    maximum = Fr(0)
    distortion = arb(0)
    for j in range(1, 7):
        harmonic = next_harmonic(harmonic, linear)
        matrix = top(base, slope, j, False)
        h, transform = matrix.hnf(transform=True)
        basis = reduced(h.tolist()[:2])
        area = int(det(*basis))
        assert abs(area) == 8*base
        # Integer kernel of the homogeneous recurrence in two reduced coordinates.
        corrections = []
        for row in matrix.tolist():
            z, w = int(det(row, basis[1])), int(det(basis[0], row))
            assert z % area == w % area == 0
            corrections.append((z//area, w//area))
        system = transform.tolist()[:2]
        rhs = [0, 0]
        for i in range(j-1):
            system.append([0]*i+[d, cross, a]+[0]*(j-2-i))
            k = j-i-2
            rhs.append(-b*moments[i+1, k]-l*moments[i, k+1]-c*moments[i, k])
        eq = fmpz_mat(system)
        assert abs(eq.det()) == 1
        sol = eq.solve(fmpz_mat([[v] for v in rhs]))
        assert all(v.denominator == 1 for v in sol.entries())
        initial = [int(v) for v in sol.entries()]

        def apply(u, v):
            for i, (dx, dy) in enumerate(corrections):
                moments[i, j-i] = initial[i]+720*(u*dx+v*dy)
            return tuple(sum(pair[z]*moments[term] for term, pair in harmonic.items())
                         for z in (0, 1))

        value = apply(0, 0)
        u = tuple(x-y for x, y in zip(apply(1, 0), value))
        v = tuple(x-y for x, y in zip(apply(0, 1), value))
        den = det(u, v)
        z, w = apply(round(Fr(-det(value, v), den)), round(Fr(-det(u, value), den)))
        error = Fr(z*z+3*w*w, label**j)
        distortion += 2*(arb(error.numerator)/error.denominator).sqrt()
        maximum = max(maximum, error)
        col = fmpz_mat([[moments[i, j-i]] for i in range(j+1)])
        assert (eq*col).entries()[2:] == rhs[2:]
        assert all(x % 720 == 0 for x in col.entries())
    return maximum, distortion


def witness_checks():
    for e, s in product((0, 1), (182, 190, 195, 196, 200)):
        error, distortion = witness(e, s)
        exponent = error.numerator.bit_length()-error.denominator.bit_length()+1
        assert distortion < 1 if s <= 190 else error > 1
        print("witness", e, s, "max square below 2^", exponent, "positive bound", 576*error < 1,
              "distortion bound", float(distortion), "coefficient above one", error > 1)


def rows_for_circle(base, slope, n):
    """Lift a basis at each grade. Scale the whole family by n!."""
    result = [CTX.constant(factorial(n))]
    for j in range(1, n+1):
        _, transform = top(base, slope, j, True).hnf(transform=True)
        polynomials = []
        for i in range(j+1):
            scale = factorial(n)//(factorial(i)*factorial(j-i))
            fx = prod((X-k for k in range(i)), start=CTX.constant(1))
            fy = prod((Y-k for k in range(j-i)), start=CTX.constant(1))
            polynomials.append(fx*fy*scale)
        for row in transform.tolist()[:2]:
            result.append(sum(int(a)*p for a, p in zip(row, polynomials)))
    return result


def mean_gram(polys, base, slope, x0, y0, label, n):
    # Write x=xbar+u, y=ybar+v-slope*u/(4S) with uncorrelated axes u,v.
    xbar = fmpq(-x0, 24*base)
    shear = fmpq(-slope, 4*base)
    ybar = fmpq(-y0, 64*base**2)+shear*xbar
    ru = fmpq(label, (24*base)**2)
    rv = fmpq(label, 3*(64*base**2)**2)
    central = {}
    means = {}
    for degree in range(2*n+1):
        for i in range(degree+1):
            j = degree-i
            value = fmpq(0)
            if not degree % 2:
                h = degree//2
                for b in range(0, j+1, 2):
                    a = degree-b
                    coef = fmpq(factorial(a)*factorial(b),
                                4**h*factorial(a//2)*factorial(b//2)*factorial(h))
                    value += comb(j, b)*shear**(j-b)*coef*ru**(a//2)*rv**(b//2)
            central[i, j] = value
            means[i, j] = sum(comb(i, a)*comb(j, b)*xbar**(i-a)*ybar**(j-b)*central[a, b]
                              for a in range(i+1) for b in range(j+1))
    terms = [(i, j) for i in range(n+1) for j in range(n+1-i)]
    data = [p.to_dict() for p in polys]
    coords = fmpq_mat([[row.get((i, j, 0), 0) for i, j in terms] for row in data])
    gram = fmpq_mat([[means[i+a, j+b] for a, b in terms] for i, j in terms])
    result = coords*gram*coords.transpose()
    scale = factorial(n)
    predicted = fmpq(scale**2)
    for j in range(1, n+1):
        area = fmpq(16*base*smooth(j)*scale**2, factorial(j)**2)
        predicted *= 3*area**2*fmpq(label, (384*base**2)**2)**(2*j)
    assert result.det() == predicted
    return result


def evaluation_checks():
    for base, slope, n in product((2, 8), (1, 3), (2, 3, 4)):
        polys = rows_for_circle(base, slope, n)
        gram = mean_gram(polys, base, slope, -2, 3, 1, n)
        evaluation, harmonics = [], []
        for i in range(2*n+1):
            point = fmpq(1-3*i*i, 1+3*i*i), fmpq(2*i, 1+3*i*i)
            x = (point[0]+2)/(24*base)
            y = (point[1]-3-16*base*slope*x)/(64*base**2)
            evaluation.append([sum(a*x**s*y**t for (s, t, _), a in p.to_dict().items())
                               for p in polys])
            harmonics.append([1]+[z for j in range(1, n+1) for z in power(point, j)])
        ratio = fmpq_mat(evaluation).det()/fmpq_mat(harmonics).det()
        assert gram.det() == ratio**2/12**n
        # The first 2n points give a singular Gram. A missing projected atom
        # cannot be replaced by sites outside the zeros of the squared vanisher.
        truncated = fmpq_mat(evaluation[:-1])
        assert truncated.rank() == 2*n and (truncated.transpose()*truncated).det() == 0
        for axis in (1, 2):
            nodes = sorted(set(row[axis] for row in harmonics[:-1]))
            vandermonde = fmpq_mat([[x**j for x in nodes] for j in range(len(nodes))])
            assert vandermonde.det() and len(nodes) <= 2*n
            assert all(prod((x-z)**2 for z in nodes) == 0 for x in nodes)
            assert prod((2-z)**2 for z in nodes) > 0
    print("evaluation determinants", 12, "singular support checks", 24)


def recover_turn(base, v0, e, target, n, stats):
    t0, slope, coeff = simple_chart(v0, e, base, target)
    a, b, cross, d, l, c = coeff
    conic = a*X**2+b*X+cross*X*Y+d*Y**2+l*Y+c
    polys = rows_for_circle(base, slope, n)
    label = 96*target+31
    gram = mean_gram(polys, base, slope, 24*v0+12*e-2, 16*t0+3, label, n)
    denominator = lcm(*(int(z.denominator) for z in gram.entries()))
    integer = fmpz_mat([[int(z*denominator) for z in row] for row in gram.tolist()])
    after, transform = integer.lll(transform=True, rep="gram", gram="exact")
    assert after == transform*integer*transform.transpose()
    dim = 2*n+1
    assert (dim*2**n)**dim*gram.det() < factorial(n)**(2*dim)
    assert dim*after[0, 0] < denominator*factorial(n)**2
    poly = sum(int(a)*p for a, p in zip(transform.tolist()[0], polys))
    eliminant = poly.resultant(conic, "y")
    assert eliminant and eliminant.degrees()[0] <= 2*n
    answer = set()
    for x, _ in univariate(eliminant, 0).roots():
        stats["roots"] += 1
        for y, _ in univariate(conic.subs({"x": int(x)}), 1).roots():
            assert poly(int(x), int(y), 0) == 0
            v = v0+base*int(x)
            t = t0+base*(slope*int(x)+4*base*int(y))
            assert first(v, e)+second(t) == target
            answer.add((v, t))
    stats["charts"] += 1
    stats["hits"] += len(answer)
    stats["empty"] += not answer
    stats["multiple"] += len(answer) > 1
    return answer


def annihilator_checks():
    stats = Counter()
    for e, origins in enumerate(((4, 0, 20), (3, 8, 6))):
        for base, origin in zip((2, 4, 8), origins):
            size = 32*base**2
            expected = direct(e, origin, size, 6)
            found = set()
            for v0, turn in product(range(base), range(6)):
                sites = recover_turn(base, v0, e, origin+turn*size, 5, stats)
                found.update((v, t, turn) for v, t in sites)
            assert found == expected
            stats["odd slots"] += sum(c % 2 for c in Counter(i for _, _, i in found).values())
    print("annihilators", dict(stats))
    stats = Counter()
    for e, turn, origin, v, t in endpoint_checks():
        base = 2**109
        target = origin+turn*2**363
        sites = recover_turn(base, v % base, e, target, 5, stats)
        assert (v, t) in sites
    for e in (0, 1):
        base, t, _, coeff, label = empty_chart(e, 207)
        target = (label-31)//96
        assert first(0, e)+second(t)-target == 2*base**2*coeff[-1]
        for offset in range(-2, 3):
            assert not recover_turn(base, 0, e, target+offset*2**723, 5, stats)
    print("scaled annihilators", dict(stats))


def superfactorial_bounds(n):
    """Bound the sum of log₂(j!) using the trapezoid error for x log x."""
    if n <= 64:
        value = sum(arb(factorial(j)).log_base(2) for j in range(1, n+1))
        return value, value
    log_n = arb(n).log()
    trapezoid = (n**2*(2*log_n-1)+1)/4+n*log_n/2
    value = (n+1)*arb(n+1).lgamma()-trapezoid
    return value/arb(2).log(), (value+log_n/8)/arb(2).log()


def first_success(low, high):
    value = int(high.floor().unique_fmpz())+1
    assert low >= value-1 and high < value
    return value


def thresholds(k, n):
    dim = 2*n+1
    radius_bits = k-30+arb(192*434175).log_base(2)/2
    constant = (16*arb(3).sqrt()).log_base(2)
    geom = constant+(n+1)*(radius_bits-arb(384).log_base(2))
    lo, hi = superfactorial_bounds(n)
    unit = legendre(n, 2)+legendre(n, 3)*arb(3).log_base(2)
    lower = geom+(unit-2*hi)/n
    upper = geom+(unit-2*lo)/n
    charge = dim*(n+arb(dim).log_base(2))/(2*n)
    plain = first_success(geom/dim, geom/dim)
    gram = first_success(lower/dim, upper/dim)
    lll = first_success((lower+charge)/dim, (upper+charge)/dim)
    bits = dim.bit_length()
    jet = arb(k)/2+arb(k)/(4*n+2)+arb(1)/2+arb(bits)/(2*n)
    price = lll+12+arb(32767).log_base(2)+2*arb(dim).log_base(2)
    print("order", n, "Gram plain, binomial", plain, gram, "LLL", lll,
          "jet", first_success(jet, jet), "LLL real", float((upper+charge)/dim),
          "dense log2 entries", float(price))


def physical():
    k, degree = H//2, 2**21
    depth = k//2-13
    radius = arb(192*401408).sqrt()
    radius_bits = k-30+radius.log_base(2)
    log_l = radius_bits-2*depth-arb(384).log_base(2)
    log_fact = arb(degree+1).lgamma()/arb(2).log()
    weights = degree+21*(degree//2)
    log_bad = arb(18*weights).log_base(2)+2*(log_fact+1024)-depth
    assert log_l > 0 and log_bad+64 < -1_000_000
    assert depth < 110731001-4 and depth < 2**27
    assert all(d-4 < k-19 for d in (110731001, 166096019))
    uniform = int(((radius_bits-arb(384).log_base(2)-arb(3).log_base(2)-51)/2)
                  .floor().unique_fmpz())
    print("regular charts", depth, "log L", log_l, "log D!", log_fact,
          "log bad upper", log_bad, "log all hits upper", log_bad+64)
    print("inert rough uniform continuous depth", uniform)
    for n in (2, 4, 8, 32, 17934, *[2**b for b in range(19, 28)]):
        thresholds(k, n)


if __name__ == "__main__":
    with ctx.workprec(128):
        lattice_checks()
        witness_checks()
        evaluation_checks()
        annihilator_checks()
        physical()
