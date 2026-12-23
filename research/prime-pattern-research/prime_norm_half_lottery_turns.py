"""Whole signed charts, integer-valued turn polynomials and projection controls."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, cos, factorial, gcd, isqrt, pi, prod, sin
from random import Random

from flint import arb, fmpq_mat, fmpz_mat

from prime_norm_half_lottery_lines import (
    arcs, chart, clipped_roots, coefficients, evaluate, integer_roots,
)
from prime_norm_half_lottery_runs import H, first, invert, progressions, second
from structure import primes_through


def valuation(n, p):
    assert n
    exponent = 0
    while n % p == 0:
        exponent += 1
        n //= p
    return exponent


def legendre(n, p):
    value = 0
    while n:
        n //= p
        value += n
    return value


def unit_cost(j, p):
    return j+legendre(j, p)


def plateaus(p, limit):
    """Merge unit balls and the scaled norm set. Return (start, price) runs."""
    starts = [(0, 0)]
    used, unit, child, pointer = p, 1, 1, 0
    while used <= limit:
        while pointer+1 < len(starts) and starts[pointer+1][0] <= child:
            pointer += 1
        a = unit_cost(unit, p)
        b = 2*child+starts[pointer][1]
        starts.append((used, min(a, b)))
        if a <= b:
            used += p-1
            unit += 1
        if b <= a:
            used += 1
            child += 1
    return starts


def cutoff_chain(p, limit):
    """First failing turn degrees at label valuations 1,3,5,..."""
    index, cost = 2*p-1, 2
    result = []
    while index <= limit:
        result.append(index)
        cost += 2*index
        left, right = 0, cost
        while left < right:
            mid = (left+right)//2
            if unit_cost(mid, p) < cost:
                left = mid+1
            else:
                right = mid
        index += (p-1)*left
    return result


def local_images():
    rng, stats = Random(167), Counter()
    odd_powers = []
    for p in (3, 5, 7, 11, 13, 17):
        q = p
        while q <= 625:
            odd_powers.append((p, q))
            q *= p
    for base, e in product((4, 8), (0, 1)):
        size = 2**14
        origin = 401408*size+rng.randrange(size//8)
        point, u, w = chart(rng.randrange(base), e, base, origin)
        a, b, cross, d, l, c = coefficients(point, u, w, e, base, origin)
        modulus = size//(2*base**2)
        for p, q in odd_powers:
            # Enumerate the actual chart over the full local residue square.
            inv = pow(modulus, -1, q)
            image = set()
            for y in range(q):
                linear, const = b+cross*y, evaluate(d, l, c, y)
                image.update((a*x*x+linear*x+const)*inv % q for x in range(q))
            want = set()
            for turn in range(q):
                label = (96*(origin+turn*size)+31) % q
                if p % 3 != 2 or not label or valuation(label, p) % 2 == 0:
                    want.add(turn)
            assert image == want
            stats["odd images"] += 1
            stats["odd pairs"] += q*q
        for q in (2, 4, 8, 16, 32, 64):
            # Fix the coordinate transverse to the odd pure coefficient.
            lead, linear = (a, b) if a % 2 else (d, l)
            values = [evaluate(lead, linear, c, z) for z in range(q*modulus)]
            assert {z//modulus % q for z in values if z % modulus == 0} == set(range(q))
            stats["dyadic images"] += 1
            stats["dyadic sites"] += len(values)
    print("chart residues", dict(stats))


def norm_points(p, count):
    """A simple independent source of dense norm values for small tests."""
    n = 0
    while count:
        if n == 0 or valuation(n, p) % 2 == 0:
            yield n
            count -= 1
        n += 1


def direct_newton(p, degree):
    # The unit progressions supply a finite test set; extend it in the zero child.
    pool = list(norm_points(p, 2*degree+20))
    child = p*p
    while child < p*degree:
        pool.extend(child*x for x in norm_points(p, 2*degree//child*p+10))
        child *= p*p
    pool = list(dict.fromkeys(pool))
    costs = [0]*len(pool)
    sites, result = [], []
    for _ in range(degree+1):
        best = min(range(len(pool)), key=costs.__getitem__)
        site = pool.pop(best)
        sites.append(site)
        result.append(costs.pop(best))
        costs = [cost+valuation(x-site, p) for cost, x in zip(costs, pool)]
    return sites, result


def order_checks():
    stats = Counter()
    for p, degree in ((5, 637), (11, 431), (17, 1073)):
        sites, costs = direct_newton(p, degree)
        steps = dict(plateaus(p, degree))
        for j, cost in enumerate(costs):
            if j in steps:
                current = steps[j]
            assert cost == current
            stats["direct prices"] += 1
        r = min(18, degree)
        extra = [x*x+3*y*y for x, y in product(range(9), repeat=2)]
        rows = [[x**j for j in range(r+1)] for x in sites[:r+1]+extra]
        hermite = fmpz_mat(rows).hnf()
        for j in range(r+1):
            assert valuation(int(hermite[j, j]), p) == costs[j]
            stats["Hermite pivots"] += 1
        for level, first_fail in enumerate(cutoff_chain(p, degree)):
            for unit in (1, 2, p+1):
                x = unit*p**(2*level+1)
                total = 0
                for j, site in enumerate(sites):
                    if total < costs[j]:
                        assert j == first_fail and total == costs[j]-1
                        stats["direct holes"] += 1
                        break
                    total += valuation(x-site, p)
                else:
                    raise AssertionError("missing hole")
        # Independent saturated spans through degree 12 for every missing value.
        for r in (4, 8, 9, 12):
            span = fmpz_mat([row[:r+1] for row in rows]).hnf().tolist()[:r+1]
            for x in range(p*p):
                if not x or valuation(x, p) % 2 == 0:
                    continue
                augmented = fmpz_mat(span+[[x**j for j in range(r+1)]]).hnf()
                unsaturated = any(valuation(int(augmented[j, j]), p) != costs[j] for j in range(r+1))
                assert unsaturated == (r >= 2*p-1)
                stats["saturation"] += 1
        print("local cutoff", p, cutoff_chain(p, 100000))
    print("Newton controls", dict(stats))


def radial_increments(limit):
    """Integer ratios of successive global leading denominators."""
    ratios = [1]*(limit+1)
    for p in primes_through(limit):
        if p == 2 or p % 3 != 2 or 2*p-1 > limit:
            power = p
            while power <= limit:
                for i in range(power, limit+1, power):
                    ratios[i] *= p
                power *= p
        else:
            previous = 0
            for pos, cost in plateaus(p, limit):
                ratios[pos] *= p**(cost-previous)
                previous = cost
    return ratios


def scan(ordinary=False):
    limit = 40000
    ratios = range(limit+1) if ordinary else radial_increments(limit)
    print("ordinary factorials" if ordinary else "whole-chart factorials")
    width = arb(32766)
    base = (width/2).log_base(2)
    lower = leading = sum_leading = fact = denom = arb(0)
    reserve = arb(0)
    before = {}
    crossed = set()
    for j in range(1, limit+1):
        log_n = arb(j).log_base(2)
        denom += arb(ratios[j]).log_base(2)
        leading += (arb(2*j-1)/j).log_base(2)
        lower += 2*denom
        legendre_max = fact+2*sum_leading-(j-1)*log_n-(2*j-1)*leading
        margins = {
            "sharp": lower-legendre_max-j*(j+1)*base,
            "Chebyshev": lower-2*j-j*(j+1)*(base-1),
        }
        for name, margin in margins.items():
            if name in crossed:
                continue
            if margin > 0:
                print("determinant", name, j, "spatial", 4*j, "previous, next", before[name], margin)
                crossed.add(name)
            else:
                assert margin < 0
                before[name] = margin
        if "reserve" not in crossed:
            # Interior interval, allowing a very small relative snapping error.
            contribution = (arb(2)**(denom-j*((width-2)/4).log_base(2)))/4
            contribution *= (1-arb(2)**-100)**(-j)
            if reserve+contribution > 1:
                print("reserve", j-1, "spatial", 2*(j-1), "previous, next", reserve, reserve+contribution)
                crossed.add("reserve")
            else:
                reserve += contribution
                assert reserve < 1
        fact += log_n
        sum_leading += leading
        if len(crossed) == 3:
            break
    assert len(crossed) == 3


def mask_checks():
    """Exhaust the necessary high-digit cells and check the mixed separator."""
    totals = Counter()
    for p, m in ((5, 1), (11, 1), (17, 1), (5, 2), (5, 3), (11, 2), (17, 2)):
        n = p**m
        modulus = n*n
        top = n*n if m == 1 else 2*n
        side = top if m == 1 else n
        masks, digits = [], []
        for h in range(m+1):
            width = p**h
            masks.append([1]+[comb(x-1, width-1) % modulus for x in range(1, top+side)])
            digits.append([comb(x, width) % modulus for x in range(top)])
        diff_mod = n*p
        dx = [(-1)**(2*n-1-i)*comb(2*n-1, i) % diff_mod for i in range(2*n)]
        dy = [(-1)**(n-1-i)*comb(n-1, i) % diff_mod for i in range(n)]
        for unit in (1, 2):
            label = modulus//p*unit
            difference = 0
            digit_zero = {}
            for x in range(top):
                for y in range(side):
                    norm = x*x+3*y*y
                    value = masks[m][x]*masks[m][y]*masks[m][x+y]
                    for h in range(m):
                        norm_digit = digits[h][x]**2+3*digits[h][y]**2
                        power = pow(norm_digit, p-2, modulus)
                        value -= label//p**(2*h)*(masks[h][x]*masks[h][y])**3*power
                    value %= modulus
                    assert ((label-norm)*value-label) % modulus == 0
                    totals["separator"] += 1
                    if x < 2*n and y < n:
                        difference += dx[x]*dy[y]*x*value
                        totals["difference"] += 1
                    if m != 1 or (x % p == y % p == 0):
                        continue
                    x1, x0 = divmod(x, p)
                    y1, y0 = divmod(y, p)
                    delta = (1-pow(x, p-1, modulus))*(1-pow(y, p-1, modulus))
                    digit, rem = divmod(delta-value, p)
                    assert not rem
                    if x1 == y1 == 0:
                        digit_zero[x0, y0] = digit
                    prediction = digit_zero[x0, y0]+x1*x0**(p-2)*(1-y0**(p-1))
                    prediction += y1*pow(y0, p-2)*(1-x0**(p-1))
                    assert (digit-prediction) % p == 0
                    totals["digit identity"] += 1
            assert difference % diff_mod == n
            totals["sharp differences"] += 1
    print("mixed checks", dict(totals))


def prime_law():
    """All choices are conditional on the same fixed slope, with a uniform start."""
    n, d_max = 32767, 2**21
    bound = (d_max+1)//3
    primes = primes_through(2*d_max)
    supply = sum(p > d_max and p % 3 == 2 for p in primes)
    assert supply >= n
    assert 21*d_max+44*n < 46_000_000
    print("packet CRT prime supply", supply)
    assert H//2-26-2*(H//6)-21*d_max > 11_000_000
    assert 131060 == 4*(n-2) and 2*(n-1) < 131060
    assert 31*601*1801 == 2**25-1
    assert all(p % 3 == 1 and p in primes for p in (31, 601, 1801))
    k, s = H//2, H//6
    vertices = 2*(k-2*s-70)
    assert 320*10**9*8*31557600 < 2**67
    print("explicit hull lower exponents, vertices and one-bit years", vertices, vertices-67)
    for degree in (131060, d_max):
        x = (degree+1)//3
        log_size, inverse_density = arb(0), arb(1)
        passing, ordinary = arb(1), arb(1)
        count = inert = 0
        for p in primes:
            if p < 5:
                continue
            if p > x:
                break
            power = p
            while power*p <= x:
                power *= p
            count += 1
            log_size += 2*arb(power).log_base(2)
            inverse_density *= arb(p)/(p-1)
            if p % 3 == 2:
                inert += 1
                passing *= (p+arb(1)/(power*power))/(p+1)
                ordinary *= arb(p-1)/p
        size = int(log_size.ceil().unique_fmpz())
        assert size < 2_100_000
        print("sieve", degree, x, count, inert, "log2 product", log_size,
              "mean mixed, inert rough, ordinary rough", passing*n, ordinary*n, n/inverse_density)
        for name, density in (("inert", ordinary), ("all", 1/inverse_density)):
            failure = (1-density)/(n*density+1-density)
            interior = (1-density)/((n-2)*density+1-density)
            print(name, "empty upper", failure, "interior only", interior)
        print("prime-row starts, two packets", 2048*count, "inert", 2048*inert)
        for start_bits in (221_461_780, 166_096_762):
            log_length = (start_bits-size-1)*arb(2).log()
            upper = 6*inverse_density/log_length
            print("full transcript", start_bits, "prime upper", upper, "min attempts",
                  (1/(2*upper)).ceil())
    assert bound == 699051


def shifted_crt(residue, step, value, modulus):
    delta = (value-residue)*pow(step, -1, modulus) % modulus
    return residue+delta*step, step*modulus


def fixture(degree):
    """Five locally impossible turns and a chart centered on a congruent conic."""
    p = 131
    size, unit = 2**(3*p-30), 2**(p+60)
    start = 401408*size+(unit//2-1)//3
    base, branch, turn = 4, 1, 2
    modulus = size//(2*base**2)
    step = 7**degree*factorial(degree)
    low = 2*base**2*(step & -step)
    t = invert(start-1, low)
    point = (0, t)
    center = first(0, branch)+second(t)
    word, period = 0, 1
    small_odd = step//(step & -step)
    word, period = shifted_crt(word, period, (center-start-turn*size)*pow(unit, -1, small_odd),
                               small_odd)
    holes = [11, 17, 23, 29, 41]
    for i, q in enumerate(holes):
        target = (q-31-96*(start+i*size))*pow(96*unit, -1, q*q)
        word, period = shifted_crt(word, period, target, q*q)
    assert 0 <= word < size//(16*unit)
    origin = start+unit*word
    for i, q in enumerate(holes):
        label = 96*(origin+i*size)+31
        assert label % (q*q) == q and pow(-3, (q-1)//2, q) == q-1
    coeff = coefficients(point, (1, 1), (0, 16), branch, base, origin)
    a, b, cross, d, l, c = coeff
    assert a == 7 and (c-turn*modulus) % step == 0
    assert (96*origin+31) % (32*unit) == 16*unit-1
    print("five-turn fixture", "anchor", word, "t", t, "bits", size.bit_length()-1)
    return origin, size, point, coeff, turn


def endpoint_checks():
    """Plant via a simultaneous linear lift, keeping both coordinates small."""
    size, unit, base = 2**363, 2**191, 4
    start = 401408*size+(unit//2-1)//3
    modulus = size//32
    step = 2**96
    stats = Counter()
    plants = []
    for branch, turn in product((0, 1), (0, 4)):
        v0 = isqrt((start+turn*size+size//32)//6)
        t0 = invert(start-first(v0, branch), step)
        diff = (start-first(v0, branch)-second(t0))//step
        inv = pow(16*t0+3, -1, unit//step)
        for j in range(2**20):
            h = (diff-j*(12*v0+6*branch-1))*inv % (unit//step)
            if h < 2**81:
                break
        assert h < 2**81
        v, t = v0+step*j, t0+step*h
        origin = first(v, branch)+second(t)-turn*size
        anchor, rem = divmod(origin-start, unit)
        assert not rem and 0 <= anchor < size//(16*unit)
        point, u, w = chart(v % base, branch, base, origin)
        coeff = coefficients(point, u, w, branch, base, origin)
        dx, dy = (v-point[0])//base, (t-point[1])//base
        det = u[0]*w[1]-w[0]*u[1]
        x = (dx*w[1]-dy*w[0])//det
        y = (dy*u[0]-dx*u[1])//det
        assert point[0]+base*(u[0]*x+w[0]*y) == v
        assert point[1]+base*(u[1]*x+w[1]*y) == t
        for a, b in directions():
            offset = a*x+b*y
            poly = projection_line(coeff, a, b, offset)
            parts = arcs(*poly, modulus, 5)
            runs = progressions(*poly, modulus.bit_length()-1)
            roots = clipped_roots(parts, runs)
            assert roots == integer_roots(poly, modulus, 5)
            assert any(evaluate(*poly, z) == turn*modulus for z in roots)
            stats["lines"] += 1
        norm_x, norm_y = 24*v+12*branch-2, 16*t+3
        label = 96*(origin+turn*size)+31
        assert norm_x**2+3*norm_y**2 == label
        plus, minus = norm_x+3*norm_y, norm_x-3*norm_y
        assert 16*norm_x**4+plus**4+minus**4 == 18*label**2
        assert 4*norm_x**2+plus**2+minus**2 == 6*label
        stats["plants"] += 1
        plants.append((branch, turn, origin, v, t))
    print("endpoint controls", dict(stats))
    return plants


def harmonics(point, degree):
    """Coefficients of (X+sqrt(-3)Y)^j in chart coordinates."""
    t = point[1]
    linear = {(0, 0): (10, 16*t+3), (1, 0): (96, 64), (0, 1): (0, 1024)}
    result = [{(0, 0): (1, 0)}]
    for _ in range(degree):
        after = {}
        for (i, j), (a, b) in result[-1].items():
            for (di, dj), (c, d) in linear.items():
                key = (i+di, j+dj)
                u, v = after.get(key, (0, 0))
                after[key] = u+a*c-3*b*d, v+a*d+b*c
        result.append(after)
    return result


def elliptic_moments(point, coeff, turn, modulus, label, degree):
    a, b, cross, d, l, c = coeff
    c -= turn*modulus
    step = a**degree*factorial(degree)
    moments = {(0, 0): Fr(1)}
    powers = harmonics(point, degree)
    maximum = Fr(0)
    for n in range(1, degree+1):
        def complete(y_power, mixed):
            moments[0, n] = Fr(y_power)
            moments[1, n-1] = Fr(mixed)
            for i in range(2, n+1):
                j = n-i
                other = b*moments[i-1, j]+cross*moments[i-1, j+1]+d*moments[i-2, j+2]
                other += l*moments[i-2, j+1]+c*moments[i-2, j]
                moments[i, j] = -other/a
            return [sum(pair[k]*moments[term] for term, pair in powers[n].items())
                    for k in (0, 1)]

        re, im = complete(0, 0)
        u, v = complete(1, 0)
        s, t = complete(0, 1)
        u, v, s, t = u-re, v-im, s-re, t-im
        det = u*t-v*s
        assert det
        first_target = (im*s-re*t)/det
        second_target = (re*v-im*u)/det
        real, imag = complete(step*round(first_target/step), step*round(second_target/step))
        error = (real**2+3*imag**2)/label**n
        assert 16*degree**2*error < 1
        maximum = max(maximum, error)
    assert all(z % factorial(degree) == 0 for term, z in moments.items() if sum(term))
    print("ellipse", len(moments), "moments, max normalized square bits below",
          maximum.denominator.bit_length()-maximum.numerator.bit_length()-1)
    return moments


def lagrange_masses(nodes, moments):
    result = []
    for i, x in enumerate(nodes):
        coeff = [1]
        for y in nodes[:i]+nodes[i+1:]:
            new = [0]*(len(coeff)+1)
            for j, c in enumerate(coeff):
                new[j] -= y*c
                new[j+1] += c
            coeff = new
        expected = sum(a*b for a, b in zip(coeff, moments))
        result.append(expected/prod(x-y for y in nodes if x != y))
    assert min(result) > 0 and sum(result) == 1
    assert all(sum(w*x**i for w, x in zip(result, nodes)) == m for i, m in enumerate(moments))
    return result


def projection_line(coeff, u, v, offset):
    if v:
        s = pow(u, -1, abs(v))
        t = (1-s*u)//v
    else:
        s, t = u, 0
    a, b, cross, d, l, c = coeff
    x, y = s*offset, t*offset
    lead = a*v*v-cross*v*u+d*u*u
    linear = v*(2*a*x+b+cross*y)-u*(2*d*y+l+cross*x)
    constant = evaluate(a, b+cross*y, c, x)+d*y*y+l*y
    return lead, linear, constant


def directions():
    return [(u, v) for u, v in product(range(-3, 4), repeat=2)
            if (u, v) > (0, 0) and gcd(u, v) == 1]


def marginal_checks():
    degree = 6
    origin, size, point, coeff, turn = fixture(degree)
    label, modulus = 96*(origin+turn*size)+31, size//32
    moments = elliptic_moments(point, coeff, turn, modulus, label, degree)
    stats = Counter()
    minimum = Fr(1)
    for u, v in directions():
        alpha = Fr(16*u-v, 1536)
        beta = Fr(v, 1024)
        center = -10*alpha-(16*point[1]+3)*beta
        amplitude_sq = label*(alpha*alpha+beta*beta/3)
        radius = isqrt(int(amplitude_sq))
        projected = [sum(comb(n, i)*u**i*v**(n-i)*moments[i, n-i] for i in range(n+1))
                     for n in range(degree+1)]
        nodes = []
        for j in range(degree+1):
            cosine = Fr(round((2**40)*cos(pi*(j+.5)/(degree+1))), 2**40)
            approx = round(center+radius*cosine)
            for offset in range(approx, approx+8):
                poly = projection_line(coeff, u, v, offset)
                runs = progressions(*poly, modulus.bit_length()-1)
                if runs:
                    break
            assert runs and (offset-center)**2 < amplitude_sq
            parts = arcs(*poly, modulus, 5)
            assert parts and not clipped_roots(parts, runs)
            assert not integer_roots(poly, modulus, 5)
            nodes.append(offset)
            stats["offsets"] += 1
        minimum = min(minimum, min(lagrange_masses(nodes, projected)))
        stats["directions"] += 1
    print("marginals", dict(stats), "smallest mass", float(minimum))
    return point, coeff, label, modulus, moments, degree


def viable_subgrid(coeff, pair):
    a, b, cross, d, l, c = coeff
    for y in range(4):
        for x in range(0, 512, 2):
            if (evaluate(a, b+cross*y, c, x)+d*y*y+l*y) % 512:
                continue
            dx, dy = 2*a*x+b+cross*y, 2*d*y+l+cross*x
            if all((v*dx-u*dy) % 32 for u, v in pair):
                return x, y
    raise AssertionError("no common subgrid")


def pair_nodes(point, label, rx, ry):
    # Approximate positions only. All subsequent membership and mass tests are exact.
    sites = []
    for j in range(16):
        angle = pi*(2*j+1)/16
        for sign in (-1, 1):
            radius = 1+sign*2**-28
            target_x = isqrt(label)*radius*cos(angle)
            target_y = isqrt(label//3)*radius*sin(angle)
            x = rx+512*round(((target_x-10)/96-rx)/512)
            y = ry+512*round(((target_y-16*point[1]-3-64*x)/1024-ry)/512)
            sites.append((x, y))
    return sites


def pair_masses(pair, sites, moments, degree):
    """Project equal weights onto the affine space of exact marginal constraints."""
    rows = [[1]*len(sites)]
    target = [1]
    for u, v in pair:
        projected = [u*x+v*y for x, y in sites]
        for n in range(1, degree+1):
            expected = sum(comb(n, i)*u**i*v**(n-i)*moments[i, n-i] for i in range(n+1))
            assert expected.denominator == 1
            target.append(int(expected))
            rows.append([z**n for z in projected])
    matrix = fmpz_mat(rows)
    rhs = fmpz_mat([[len(sites)*z-sum(row)] for row, z in zip(rows, target)])
    gram = matrix*matrix.transpose()
    correction = fmpq_mat(matrix.transpose())*gram.solve(rhs)
    weights = (correction+fmpq_mat([[1]]*len(sites)))/len(sites)
    assert min(weights.entries()) > 0
    assert fmpq_mat(matrix)*weights == fmpq_mat([[z] for z in target])
    return min(weights.entries())


def paired_checks(point, coeff, label, modulus, moments, degree):
    pairs = list(combinations(directions(), 2))
    pairs.extend([((1, 0), (1, 16)), ((1, 0), (2**200, 1))])
    stats = Counter()
    minimum = 1
    grids = {}
    checked = set()
    for pair in pairs:
        subgrid = viable_subgrid(coeff, pair)
        if subgrid not in grids:
            grids[subgrid] = pair_nodes(point, label, *subgrid)
        sites = grids[subgrid]
        for x, y in sites:
            a, b, cross, d, l, c = coeff
            value = evaluate(a, b+cross*y, c, x)+d*y*y+l*y
            assert 0 < value < 4*modulus and value % modulus
            for u, v in pair:
                offset = u*x+v*y
                if (u, v, offset) in checked:
                    continue
                poly = projection_line(coeff, u, v, offset)
                runs = progressions(*poly, modulus.bit_length()-1)
                parts = arcs(*poly, modulus, 5)
                assert runs and parts and not clipped_roots(parts, runs)
                assert not integer_roots(poly, modulus, 5)
                checked.add((u, v, offset))
        minimum = min(minimum, pair_masses(pair, sites, moments, degree))
        stats["pairs"] += 1
        stats["joint masses"] += len(sites)
    stats["distinct lines"] = len(checked)
    stats["grids"] = len(grids)
    print("paired projections", dict(stats), "minimum", float(arb(minimum)))
    for n, expected in ((2, (6, 0, 18)), (4, (18, 0, 108, 0, 162))):
        powers = [comb(n, j)*(3**j+(-3)**j) for j in range(n+1)]
        powers[0] += 2**n
        assert tuple(powers) == expected


if __name__ == "__main__":
    local_images()
    order_checks()
    scan(ordinary=True)
    scan()
    mask_checks()
    prime_law()
    endpoint_checks()
    paired_checks(*marginal_checks())


