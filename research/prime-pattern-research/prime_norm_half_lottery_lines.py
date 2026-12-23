"""Exact clipped line tests and moment certificates for the signed norm reader."""

from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import product
from math import factorial, gcd, isqrt, lcm, prod
from random import Random

from flint import arb, fmpz_mat

from prime_norm_half_lottery_runs import H, det, first, invert, progressions, second
from prime_norm_half_lottery_lifts import simple
from structure import primes_through


def two_part(n):
    return n & -n


def odd(n):
    return n//two_part(n)


def evaluate(a, b, c, z):
    return (a*z+b)*z+c


def interval(a, b, c):
    """Integer sites with a*z²+b*z+c <= 0, including a tangency."""
    disc = b*b-4*a*c
    if disc < 0:
        return range(0)
    root = isqrt(disc)
    return range(-((root+b)//(2*a)), (root-b)//(2*a)+1)


def arcs(a, b, c, modulus, turns):
    outer = interval(a, b, c-(turns-1)*modulus)
    inner = interval(a, b, c+1)
    if not inner:
        return [outer] if outer else []
    parts = [range(outer.start, inner.start), range(inner.stop, outer.stop)]
    return [part for part in parts if part]


def intersect(part, start, period):
    return range(part.start+(start-part.start) % period, part.stop, period)


def clipped_roots(parts, runs):
    return {z for part in parts for r, p in runs for z in intersect(part, r, p)}


def moment_rule(runs):
    """Return the residue and period of the mean, and the variance modulus."""
    r, p = runs[0]
    if len(runs) == 1:
        return r, p, 2*p*p
    s, period = runs[1]
    assert p == period
    gap = gcd(p, r-s)
    return r, gap, p*gap


def variance_window(parts, mean):
    lo, hi = parts[0].start, parts[-1].stop-1
    minimum = 0
    if len(parts) == 2 and parts[0].stop <= mean < parts[1].start:
        minimum = (mean-parts[0].stop+1)*(parts[1].start-mean)
    return minimum, (mean-lo)*(hi-mean)


def feasible(parts, runs):
    if not parts or not runs:
        return None
    r, step, period = moment_rule(runs)
    hull = range(parts[0].start, parts[-1].stop)
    for mean in intersect(hull, r, step):
        low, high = variance_window(parts, mean)
        residue = 0 if len(runs) == 1 else -(mean-r)*(mean-runs[1][0])
        variance = low+(residue-low) % period
        if variance <= high:
            return mean, variance
    return None


def lattice_check(runs, stats):
    """Independent lattice of evaluations on each complete arithmetic progression."""
    sites = [r+j*p for r, p in runs for j in range(7)]
    mat = fmpz_mat([[x**i for i in range(7)] for x in sites]).hnf()
    r, step, period = moment_rule(runs)
    for i in range(7):
        if len(runs) == 1:
            want = step**i*factorial(i)
        else:
            j = i//2
            want = step**(i % 2)*period**j*two_part(factorial(j))*odd(factorial(i))
        assert mat[i, i] == want
        stats["pivots"] += 1
    for mean, variance in product(range(-3, 4), (0, 1, 2, 6, 12, 20, 42)):
        u, v = mean-int(mat[0, 1]), mean**2+variance-int(mat[0, 2])
        span = u % step == 0 and (v-(u//step)*int(mat[1, 2])) % period == 0
        residue = 0 if len(runs) == 1 else -(mean-r)*(mean-runs[1][0])
        assert span == ((mean-r) % step == 0 and (variance-residue) % period == 0)
        stats["moment tests"] += 1


def small():
    stats, unique = Counter(), set()
    for bits, a, b, c in product(range(1, 7), range(1, 6), range(-3, 4), range(-3, 4)):
        modulus = 2**bits
        runs = progressions(a, b, c, bits)
        full = {z for z in range(modulus) if evaluate(a, b, c, z) % modulus == 0}
        assert clipped_roots([range(modulus)], runs) == full
        stats["quadratics"] += 1
        stats["residues"] += modulus
        if runs and tuple(runs) not in unique:
            lattice_check(runs, stats)
            unique.add(tuple(runs))
        parts = arcs(a, b, c, modulus, 5)
        sites = [z for piece in parts for z in piece]
        brute = [z for z in range(-32, 33) if 0 <= evaluate(a, b, c, z) <= 4*modulus]
        assert sites == brute
        actual = clipped_roots(parts, runs)
        witness = feasible(parts, runs)
        assert witness or not actual
        if sites:
            for mean in range(sites[0], sites[-1]+1):
                extremes = [(mean-x)*(y-mean) for x in sites for y in sites if x <= mean <= y]
                assert variance_window(parts, mean) == (min(extremes), max(extremes))
                stats["envelopes"] += 1
        stats["false"] += bool(witness) and not actual
    print("coefficient grid", dict(stats), "distinct nonempty classes", len(unique))


def metric(u, w):
    return 3*u[0]*w[0]+4*u[1]*w[1]


def combine(i, u, j, w):
    return i*u[0]+j*w[0], i*u[1]+j*w[1]


def chart(v, e, base, origin):
    t = invert(origin-first(v, e), base)
    unit = pow(16*t+3, -1, 4*base)
    slope = -(12*v+6*e-1+6*base)*unit % (4*base)
    dz = (origin-first(v, e)-second(t))//base*unit % (4*base)
    u, w = (1, slope), (0, 4*base)
    while True:
        if metric(u, u) > metric(w, w):
            u, w = w, u
        norm, dot = metric(u, u), metric(u, w)
        if 2*abs(dot) <= norm:
            break
        w = combine(1, w, -((2*dot+norm)//(2*norm)), u)
    assert abs(det(u, w)) == 4*base and norm <= 16*base
    return (v, t+base*dz), u, w


def singular(u, w):
    choices = []
    for i, j in product(range(-2, 3), repeat=2):
        if gcd(i, j) != 1 or (i, j) < (0, 0):
            continue
        h = combine(i, u, j, w)
        if gcd(*h) != 2:
            continue
        other = w if abs(i) == 1 else u
        assert abs(det(h, other)) == abs(det(u, w))
        choices.append((metric(h, h), h, other))
    return min(choices)[1:]


def coefficients(point, u, w, e, base, origin):
    v, t = point
    gradient = (12*v+6*e-1, 16*t+3)
    b, l = (sum(x*y for x, y in zip(gradient, h))//(2*base) for h in (u, w))
    c, rem = divmod(first(v, e)+second(t)-origin, 2*base**2)
    a, cross, d = metric(u, u), 2*metric(u, w), metric(w, w)
    assert not rem and c % 2 == (a+b) % 2 == (d+l) % 2 == 0
    return a, b, cross, d, l, c


def projected(coeff, modulus, turns):
    a, b, cross, d, l, c = coeff
    return interval(4*a*d-cross**2, 4*a*l-2*b*cross,
                    4*a*(c-(turns-1)*modulus)-b*b)


def restriction(coeff, y):
    a, b, cross, d, l, c = coeff
    return a, b+cross*y, evaluate(d, l, c, y)


def local_classes(coeff, modulus):
    """All offsets admitting a dyadic root, before real clipping."""
    a, b, cross, d, l, c = coeff
    if two_part(a) != 4:
        return [(0, 1)]
    assert b % 4 == 0 and cross % 8 == 4 and d*l % 2 == 1
    simple_offsets = [y for y in range(8) if (b+cross*y) % 8 == 4 and
                      evaluate(d, l, c, y) % 8 == 0]
    y0, = [y for y in range(4) if (b+cross*y) % 8 == 0 and
           evaluate(d, l, c, y) % 4 == 0]
    assert len(simple_offsets) == 1
    reduced = modulus//4
    precision = reduced.bit_length()-1

    def disc(t):
        _, linear, constant = restriction(coeff, y0+4*t)
        return (linear//8)**2-(a//4)*(constant//4)

    constant = disc(0)
    lead = (disc(2)-2*disc(1)+constant)//2
    linear = disc(1)-lead-constant
    assert lead % 2 == 0 and linear % 2 == 1
    squares = [(0, reduced)]
    squares += [(2**j, 2**min(precision, j+3)) for j in range(0, precision, 2)]
    result = [(simple_offsets[0], 8)]
    for target, step in squares:
        t = simple(lead, linear, constant-target, (target-constant) % 2, step)
        result.append((y0+4*t, 4*step))
    return result


def direct(e, origin, size, turns):
    last = origin+(turns-1)*size
    lookup = defaultdict(list)
    for t in interval(8, 3, -last):
        value = second(t)
        lookup[value % size].append((t, value))
    result = set()
    for v in interval(6, 6*e-1, e-last):
        f = first(v, e)
        for t, g in lookup.get((origin-f) % size, []):
            turn = (f+g-origin)//size
            if 0 <= turn < turns:
                result.add((v, t, turn))
    return result


def scan(e, origin, base, modulus, turns, pick, stats):
    result = set()
    size = 2*base**2*modulus
    bits = modulus.bit_length()-1
    for v in range(base):
        point, u, w = chart(v, e, base, origin)
        if pick == "singular":
            u, w = singular(u, w)
        coeff = coefficients(point, u, w, e, base, origin)
        offsets = projected(coeff, modulus, turns)
        batches = local_classes(coeff, modulus)
        viable = [y for r, p in batches for y in intersect(offsets, r, p)]
        keep = set(viable)
        assert len(keep) == len(viable)
        stats["charts"] += 1
        stats["batches"] += len(batches)
        stats["offsets"] += len(offsets)
        stats["retained"] += len(keep)
        for y in offsets:
            poly = restriction(coeff, y)
            runs = progressions(*poly, bits)
            assert bool(runs) == (y in keep)
            parts = arcs(*poly, modulus, turns)
            hits = clipped_roots(parts, runs)
            answer = feasible(parts, runs)
            assert answer or not hits
            if answer:
                mean, variance = answer
                turn, rem = divmod(evaluate(*poly, mean)+poly[0]*variance, modulus)
                assert not rem and 0 <= turn < turns
            stats["empty clip"] += not parts
            stats["occupied lines"] += bool(hits)
            stats["hits"] += len(hits)
            stats["passes"] += bool(answer)
            if answer and not hits:
                stats["false", len(runs)] += 1
            if len(runs) == 2 and parts:
                _, step, level = moment_rule(runs)
                span = parts[-1].stop-1-parts[0].start
                if span**3 < 8*step*level:
                    stats["degree four guaranteed"] += 1
                    stats["degree four saves"] += bool(answer) and not hits
            for z in hits:
                vx, tx = combine(z, u, y, w)
                vx, tx = point[0]+base*vx, point[1]+base*tx
                i, rem = divmod(first(vx, e)+second(tx)-origin, size)
                assert not rem and 0 <= i < turns
                assert (vx, tx, i) not in result
                result.add((vx, tx, i))
    return result


def panels():
    rng = Random(166)
    for turns, sizes, moduli in ((11, (4, 8, 16, 32), (16, 64, 256)),
                                 (32767, (8, 16), (16, 64))):
        totals = {"shortest": Counter(), "singular": Counter()}
        for base, modulus in product(sizes, moduli):
            size = 2*base**2*modulus
            origin = (32 if turns == 11 else 401408)*size+rng.randrange(size//8)
            for e in (0, 1):
                true = direct(e, origin, size, turns)
                for pick, stats in totals.items():
                    assert scan(e, origin, base, modulus, turns, pick, stats) == true
        for pick, stats in totals.items():
            print("panels", turns, pick, dict(stats))


def log_floor(number):
    # FLINT checks the unique integer enclosure, including exact powers of two.
    value = (arb(number).log_base(2)*2**22).floor().unique_fmpz()
    assert value is not None
    return int(value)


def determinant_scan():
    limit, unit = 40000, 2**22
    logs = [0]+[log_floor(n) for n in range(1, 2*limit+1)]
    inert = [1]*(2*limit+1)
    for p in primes_through(2*limit):
        if p == 2 or p % 3 != 2:
            continue
        power = p
        while power <= 2*limit:
            for i in range(power, 2*limit+1, power):
                inert[i] *= p
            power *= p
    for name in ("ordinary", "inert", "paired"):
        log_width = logs[32766]-2*unit
        if name == "paired":
            log_width = logs[32766]-logs[7]-2*unit-1
        lower = upper = cumulative_lo = cumulative_hi = 0
        previous = None
        for n in range(1, limit+1):
            if name == "ordinary":
                entry = logs[n]
                error = 1
            elif name == "inert":
                # The increment is n divided by its inert part, times two inert parts.
                entry = logs[n//inert[n]]+logs[inert[2*n-1]]+logs[inert[2*n]]
                error = 3
            else:
                entry = logs[2*n-1]+logs[2*n]-unit
                error = 2
            lower += entry
            upper += entry+error
            cumulative_lo += 2*lower
            cumulative_hi += 2*upper
            margin = cumulative_lo-2*n*unit-n*(n+1)*(log_width+2)
            ceiling = cumulative_hi-2*n*unit-n*(n+1)*log_width
            if margin > 0:
                print("turn determinant", name, n, "degree", 4*n, "previous upper, lower",
                      previous/unit, margin/unit)
                break
            assert ceiling <= 0
            previous = ceiling
        else:
            raise AssertionError("no determinant crossing")


def falling(x, order):
    return prod(x-i for i in range(order))


def certificate_cost():
    # Charge each correction its worst possible half-step, including snapped nodes.
    stretch = Fr(2**19, 2**19-1)
    base = sum(factorial(2*j+1)*(Fr(2, 4680)*stretch)**j/4 for j in range(1, 63))
    base += factorial(126)*(Fr(2, 4680)*stretch)**63/4
    mean = sum(factorial(2*j)*(Fr(2, 4680)*stretch)**j/4 for j in range(1, 65))
    ratio = Fr(8, 4680)*stretch
    tail = ratio**64/(4*(1-ratio))
    fail = factorial(127)*Fr(14, 32766)**63/4
    shifted_fail = factorial(130)*Fr(14, 32766)**65/4
    assert base+tail < Fr(".747") and mean+tail < Fr(".265")
    assert fail > 4 and shifted_fail > Fr("1.6")
    print("Chebyshev reserves and adjacent single costs",
          *(float(x) for x in (base, fail, mean, shifted_fail, tail)))
    # A common residue can fool a separator which discards the actual values.
    sites = (0, 4, 12)
    mass = (Fr(41, 48), Fr(3, 32), Fr(5, 96))
    assert sum(mass) == 1 and sum(x*w for x, w in zip(sites, mass)) == 1
    assert sum(x*x*w for x, w in zip(sites, mass)) == 9
    assert all((x*x+7) % 8 == 7 for x in sites)
    assert sum((7-(x*x+7))*w for x, w in zip(sites, mass)) == -9
    mu = (lcm(*range(1, 130, 2))-1)//2
    assert all((mu-j) % (2*j+1) == 0 for j in range(65))
    assert mu.bit_length() < 256


def integer_roots(poly, modulus, turns):
    a, b, c = poly
    answer = set()
    for i in range(turns):
        disc = b*b-4*a*(c-i*modulus)
        if disc < 0:
            continue
        root = isqrt(disc)
        if root*root == disc:
            for top in (-b-root, -b+root):
                if top % (2*a) == 0:
                    answer.add(top//(2*a))
    return answer


def legal():
    stats = Counter()
    rng = Random(166)
    n, period = 32767, 2**25-1
    for p in (251, 501):
        size, unit, base = 2**(3*p-30), 2**(p+60), 2**(p//2)
        start = 401408*size+(unit//2-1)//3
        count = size//(16*unit)
        initial = n*size*pow(unit, -1, period) % period
        initial += period*(1-initial % 2)
        modulus = size//(2*base**2)
        for e, row, turn in product((0, 1), (0, 1023), (0, n-1)):
            stride = unit*(initial+2*period*rng.randrange(count//2**36))
            v = isqrt((start+stride*row+turn*size+size//32)//6)
            t = invert(start-first(v, e), unit)
            origin = first(v, e)+second(t)-turn*size
            anchor, rem = divmod(origin-start-stride*row, unit)
            assert not rem and 0 <= anchor < count
            assert stride % period == n*size % period
            assert (96*origin+31) % (32*unit) == 16*unit-1
            point, u, w = chart(v % base, e, base, origin)
            # Preserve the chart, vary the high anchor, and keep the same line.
            gap = max(1, 4*base**2//unit)
            alt = anchor % gap+gap*rng.randrange(count//gap)
            assert alt < count and alt != anchor
            delta = v-point[0], t-point[1]
            area = base*det(u, w)
            x, y = det(delta, w)//area, det(u, delta)//area
            assert combine(x, u, y, w) == (delta[0]//base, delta[1]//base)
            for chosen in (anchor, alt):
                new = start+unit*chosen+stride*row
                assert chart(v % base, e, base, new) == (point, u, w)
                coeff = coefficients(point, u, w, e, base, new)
                poly = restriction(coeff, y)
                parts = arcs(*poly, modulus, n)
                runs = progressions(*poly, modulus.bit_length()-1)
                roots = clipped_roots(parts, runs)
                assert roots == integer_roots(poly, modulus, n)
                assert (x in roots) == (chosen == anchor)
                assert bool(runs) == any((y-r) % step == 0
                                         for r, step in local_classes(coeff, modulus))
                if chosen == anchor:
                    assert evaluate(*poly, x) == turn*modulus
                    stats["endpoint plants"] += 1
                else:
                    stats["empty alternatives"] += not roots
                stats["discriminants"] += n
    print("scaled legal lines", dict(stats))


def paired_measure(c, modulus, order, mean):
    """Round the Y moments by signed differences on actual integer pairs."""
    # X=z(z+1)=M Y−c. Select the positive endpoint below each target.
    nodes = []
    for j in range(order+1):
        target = 1+4600*j//order
        z = (isqrt(1+4*(modulus*target-c))-1)//2
        y = Fr(z*(z+1)+c, modulus)
        assert 0 < 7*y < 32766 and z > mean
        nodes.append((z, y))
    weights = [Fr(1, len(nodes))]*len(nodes)
    for j in range(1, order+1):
        moment = sum(w*y**j for w, (_, y) in zip(weights, nodes))
        low = sum(w*falling(y, j) for w, (_, y) in zip(weights, nodes))-moment
        rem = sum(w*prod(z*(z+1)-i*(i+1) for i in range(j))
                  for w, (z, _) in zip(weights, nodes))-modulus**j*moment
        assert low.denominator == rem.denominator == 1
        even = two_part(factorial(j))
        odd_mod = odd(factorial(2*j))
        if (mean-j) % (2*j+1):
            odd_mod *= 2*j+1
        first_target = -int(low) % even
        right = (-int(rem)*pow(modulus, -j, odd_mod)-first_target) % odd_mod
        residue = first_target+even*(right*pow(even, -1, odd_mod) % odd_mod)
        step = even*odd_mod
        target = residue+step*((moment-residue+Fr(step, 2))//step)
        assert abs(target-moment) <= Fr(step, 2)
        for i in range(j+1):
            divisor = prod(nodes[i][1]-nodes[k][1] for k in range(j+1) if k != i)
            weights[i] += (target-moment)/divisor
        assert min(weights) > 0 and sum(weights) == 1
    mass = {}
    for w, (z, y) in zip(weights, nodes):
        assert y.denominator != 1
        mass[z] = w*Fr(z+1+mean, 2*z+1)
        mass[-z-1] = w*Fr(z-mean, 2*z+1)
    assert min(mass.values()) > 0 and sum(mass.values()) == 1
    for j in range(2*order+2):
        value = sum(w*falling(z, j) for z, w in mass.items())
        assert value.denominator == 1 and value % odd(factorial(j)) == 0
    for j in range(order+1):
        for power in (0, 1):
            value = sum(w*z**power*falling(Fr(z*(z+1)+c, modulus), j)
                        for z, w in mass.items())
            assert value.denominator == 1 and value % two_part(factorial(j)) == 0
    print("paired", order, "mean", mean, "sites", len(mass), "min mass", float(min(mass.values())))


def empty_pair():
    p, n = 251, 32767
    size, unit = 2**(3*p-30), 2**(p+60)
    start = 401408*size+(unit//2-1)//3
    modulus = size//32
    value = first(132, 1)+second(-96)
    anchor = (value-start)*pow(unit, -1, 7) % 7
    first_empty = None
    empty = 0
    for index in range(128):
        word = anchor+7*index
        assert 0 <= word < size//(16*unit)
        origin = start+word*unit
        c, rem = divmod(value-origin, 224)
        assert not rem and c % 2 == 0
        poly = 7, 7, 7*c
        for z in (-3, -1, 0, 1, 2):
            signed = first(132+4*z, 1)+second(-96+4*z)
            assert signed-origin == 32*evaluate(*poly, z)
        roots = progressions(*poly, modulus.bit_length()-1)
        assert len(roots) == 2
        if not clipped_roots(arcs(*poly, modulus, n), roots):
            empty += 1
            if first_empty is None:
                first_empty = c
    assert first_empty is not None
    assert not integer_roots((7, 7, 7*first_empty), modulus, n)
    # The two real sites at turn zero have an exact integer moment recurrence.
    disc = 1-4*first_empty
    assert first_empty < 0 and isqrt(disc)**2 != disc
    real = [1, 0]
    for _ in range(11):
        real.append(-real[-1]-first_empty*real[-2])
    assert all(real[i+2]+real[i+1]+first_empty*real[i] == 0 for i in range(11))
    print("paired empty lines", empty, "of 128", "first anchor residue", anchor)
    paired_measure(first_empty, modulus, 6, 0)
    paired_measure(first_empty, modulus, 6, (lcm(*range(1, 14, 2))-1)//2)


def sharp_scan():
    # c_j is the leading coefficient of the degree-j Legendre polynomial.
    precision = 1535
    inert = [1]*(2*precision+1)
    for p in primes_through(2*precision):
        if p == 2 or p % 3 != 2:
            continue
        power = p
        while power <= 2*precision:
            for i in range(power, 2*precision+1, power):
                inert[i] *= p
            power *= p
    for name, width, limit in (("inert", 32766, 1535), ("paired", 32766, 106)):
        c_sum = log_fact = leading = lower = log_denom = arb(0)
        log_width = (arb(width)/(2 if name == "inert" else 14)).log_base(2)
        before = None
        for n in range(1, limit+1):
            log_n = arb(n).log_base(2)
            leading += (arb(2*n-1)/n).log_base(2)
            if name == "inert":
                increment = n//inert[n]*inert[2*n-1]*inert[2*n]
            else:
                increment = n*(2*n-1)
            log_denom += arb(increment).log_base(2)
            lower += 2*log_denom
            interval = log_fact+2*c_sum-(n-1)*log_n-(2*n-1)*leading
            margin = lower-interval-n*(n+1)*log_width
            if margin > 0:
                assert before < 0
                print("exact maximum", name, n, 4*n, before, margin)
                break
            assert margin < 0
            before = margin
            c_sum += leading
            log_fact += log_n
        else:
            raise AssertionError("no exact crossing")


def physical():
    k = H//2
    for s in (110_730_931, 110_730_932, 110_730_933):
        width_squared = Fr(434175, 6)*Fr(2)**(H-59-3*s)
        lines = 1+isqrt(int(width_squared))
        assert lines == {110_730_931: 5, 110_730_932: 2, 110_730_933: 1}[s]
        print("projection", s, float(width_squared)**.5, lines, "per packet", lines, "times 2^", s+11)
    s = 2*k//5-20
    assert H-60-2*s > 3*(s+4)
    assert H-60-2*s > s+4+22
    assert 401408*2**(H-59-5*s) > 96*2**50
    assert k-35 > H//4+6*29+18
    # Upper tail of the divisor count, via partial summation.
    tail = 2*(2+arb(32765).log())/32765
    rest = 2*(2+arb(2**20).log())/2**20
    bad = arb("4.001")*(arb("8.01")*tail+32*rest)
    assert bad < arb(".029") and arb(".029")/arb(".39") < arb(".075")
    assert arb(".276")*arb(2).sqrt()*arb(".99999") > arb(".39")
    # The powers below are computed with exponents alone.
    print("regular bit range", 64, s, "bad offset coefficient <", bad)


if __name__ == "__main__":
    small()
    panels()
    legal()
    certificate_cost()
    empty_pair()
    determinant_scan()
    sharp_scan()
    physical()


