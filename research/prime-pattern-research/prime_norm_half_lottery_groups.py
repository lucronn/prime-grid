"""Exact small replays for the shared projection and grouped-site moments."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

from pell import floor_sum
from prime_norm_half_lottery_carries import centered, two_part
from prime_norm_half_lottery_lifts import progressions
from prime_norm_half_lottery_orbits import branch_data, decode, scan
from prime_norm_half_lottery_plateaus import first, high_root, inverse, second
from prime_norm_half_lottery_runs import gauss


def grid(origin, slope, step, window, rows, stats):
    """Report every (row, integer) in the strip, including repeated periods."""
    def prefix(stop):
        stats["prefix counts"] += 1
        return (floor_sum(stop, step, -slope, window-origin)
                - floor_sum(stop, step, -slope, -window-1-origin))

    def visit(left, right, below, above):
        if below == above:
            return
        if right == left+1:
            last = (window-origin-slope*left)//step
            for z in range(last-(above-below)+1, last+1):
                yield left, z
            return
        mid = (left+right)//2
        count = prefix(mid)
        yield from visit(left, mid, below, count)
        yield from visit(mid, right, count, above)

    yield from visit(0, rows, 0, prefix(rows))


def parameters(target, size, s, n):
    q = 4*size//n
    root = inverse(s, target, 0, size*q)
    unit = pow(12*root-1, -1, q*n)
    slope = -(16*s+3)*unit % (q*n)
    curvature = -(4+3*slope**2)*unit % (2*n)
    return (root+size//2)//size % q, unit, slope, curvature


def joint_hits(target, size, s, n, radius, stride, basis, pairs, stats):
    """Invert both strip coordinates before doing any per-child lift."""
    m = size//n
    q = 4*m
    step = q//(2*n)
    high, unit, slope, curvature = parameters(target, size, s, n)
    r = centered(inverse(s, target, 0, size), size)
    (mult1, c1), (mult2, c2) = basis
    a1, a2 = mult1//3, mult2//3
    det = a1*c2-a2*c1
    assert abs(det) == q
    window = (radius+2)*(abs(mult2)+abs(c2))
    hits = set()
    for row, z1 in pairs:
        b1 = mult1*high % q + row*(mult1*stride*unit % q) + step*z1
        start = mult2*high % q + row*(mult2*stride*unit % q)
        for z2 in range(-((window+start)//step), (window-start)//step+1):
            stats["joint pairs"] += 1
            b2 = start+step*z2
            ordinate, rem = divmod(n*(a2*b1-a1*b2), det)
            if rem:
                continue
            y, child = divmod(ordinate, n)
            for (mult, short), z in zip(basis, (z1, z2)):
                quotient = (mult*slope-short)//q
                if (2*quotient*child+mult*curvature*child**2-z) % (2*n):
                    break
            else:
                stats["compatible pairs"] += 1
                folded, rem = divmod(n*(c2*b1-c1*b2), det)
                assert not rem
                triple = 3*r+m*folded
                if triple % 3 == 1:
                    continue
                e = int(triple % 3 == 2)
                v = (-triple-1 if e else triple)//3
                x = (v+size//2)//size
                if abs(x) > radius or abs(y) > radius:
                    continue
                value = first(v, e)+second(s+m*ordinate)-target-row*size*stride
                if value % (2*size**2) == 0:
                    hits.add((child, e, x, y, row))
    return hits


def selector(target, size, s, n, radius, rows, stride, stats):
    m = size//n
    q = 4*m
    high, unit, slope, curvature = parameters(target, size, s, n)
    basis = gauss((3, 3*slope % q), (0, q))
    mult, short = basis[0]
    quotient, rem = divmod(mult*slope-short, q)
    length = abs(mult)+abs(short)
    assert not rem and mult and length**2 <= 9*q
    origin = mult*high % q
    step = q//(2*n)
    row_step = mult*stride*unit % q
    window = (radius+2)*length
    pairs = list(grid(origin, row_step, step, window, rows, stats))
    reference = []
    for row in range(rows):
        offset = origin+row_step*row
        for z in range(-((window+offset)//step), (window-offset)//step+1):
            reference.append((row, z))
    assert pairs == reference
    stats["grid pairs"] += len(pairs)
    emitted = set()
    for row, z in pairs:
        pieces = progressions(mult*curvature, 2*quotient, -z, n.bit_length())
        for start, period in pieces:
            for child in range(start, n, period):
                stats["root visits"] += 1
                emitted.add((child, row))
    stats["distinct root rows"] += len(emitted)
    stats["root children"] += len({c for c, _ in emitted})
    projected = set()
    flat = set()
    r = centered(inverse(s, target, 0, size), size)
    for child, row in product(range(n), range(rows)):
        t = s+m*child
        value = target+size*stride*row
        low = centered(inverse(t, value, 0, size), size)
        jump, rem = divmod(low-r, m)
        assert not rem and abs(jump) < n
        correction, rem = divmod(short*child-mult*jump, n)
        assert not rem and abs(correction) < length
        linear = origin+row_step*row+step*2*quotient*child
        predicted = linear+step*mult*curvature*child**2
        actual = mult*high_root(t, value, 0, size, q)
        assert (predicted+correction-actual) % q == 0
        assert ((child, row) in emitted) == (abs(centered(predicted, q)) <= window)
        if abs(centered(linear, q)) <= window:
            flat.add((child, row))
        if abs(centered(actual, q)) <= radius*length+2*abs(mult//3):
            projected.add((child, row))
    assert projected <= emitted
    stats["projected rows"] += len(projected)
    joint = joint_hits(target, size, s, n, radius, stride, basis, pairs, stats)
    return projected, flat, joint


def exact(target, size, s, stride, hits):
    lows = branch_data(target, size, s)
    return {(e, x, y, row) for e, x, y, row in hits
            if first(lows[e]+size*x, e)+second(s+size*y) == target+size*stride*row}


def largest_gap(values, period):
    ordered = sorted(set(values))
    return max(b-a for a, b in zip(ordered, ordered[1:]+[ordered[0]+period]))


def multiplier_checks(target, size, s, n, radius, stats):
    """Use integer units of 1/(2n), even if the reduced modulus is tiny."""
    q = 4*size//n
    high, _, slope, curvature = parameters(target, size, s, n)
    highs = [high_root(s+i*size//n, target, 0, size, q) for i in range(n)]
    for raw in range(-q//2, q//2):
        if not raw:
            continue
        factor = gcd(raw, q)
        a, reduced = raw//factor, q//factor
        short = centered(3*a*slope, reduced)
        quotient = (3*a*slope-short)//reduced
        power = gcd(factor, quotient, n)
        length = 3*abs(a)+abs(short)
        indices = [(2*quotient*i+factor*3*a*curvature*i*i) % (2*n) for i in range(n)]
        gap = largest_gap(indices, 2*n)
        assert gap <= 8*power
        corrected = [3*a*u % reduced for u in highs]
        for z, u in zip(indices, corrected):
            error = centered(2*n*(u-3*a*high)-reduced*z, 2*n*reduced)
            assert abs(error) < 2*n*length
        assert 2*n*largest_gap(corrected, reduced) <= reduced*gap+4*n*length
        distance = min(abs(centered(u, reduced)) for u in corrected)
        assert n*distance <= n*length+2*power*reduced
        if distance > radius*length:
            assert n*radius*length < 4*power*reduced
            stats["separating multipliers"] += 1
        stats["multipliers"] += 1
        stats["fractional grids"] += reduced < 2*n


def group_checks():
    rng = Random(176)
    rows = 4
    total = Counter()
    for h in (8, 10, 12, 16, 18):
        stats = Counter()
        size = 2**h
        for d in range(1, min(5, (h-2)//2)+1):
            n = 2**d
            m = size//n
            for radius, trial in product((2, 4, 8), range(8)):
                s = rng.randrange(m)-size//2
                stride = (2*rng.randrange(size)+1) << (trial//2)
                target = rng.randrange(2*size**2)
                plant = None
                if trial % 2:
                    child = rng.randrange(n)
                    e, row = (trial//2) % 2, rng.randrange(rows)
                    x, y = (rng.randint(-radius, radius) for _ in range(2))
                    v = rng.randrange(size)-size//2+size*x
                    t = s+m*child+size*y
                    target = first(v, e)+second(t)-size*stride*row
                    plant = child, (e, x, y, row)
                elif trial == 0 and radius == 2 and h <= 12:
                    multiplier_checks(target, size, s, n, radius, stats)
                args = target, size, s, n, radius, rows, stride
                projected, flat, joint = selector(*args, stats)
                stats["groups"] += 1
                reference = set()
                for child in range(n):
                    t = s+m*child
                    expected = scan(target, size, t, radius, rows, stride)
                    reference.update((child, *hit) for hit in expected)
                    truth = exact(target, size, t, stride, expected)
                    stats["children"] += 1
                    stats["scan steps"] += 2*rows*(2*radius+1)
                    stats["parent hits"] += len(expected)
                    stats["integer hits"] += len(truth)
                    stats["flat losses"] += sum((child, j) not in flat for *_, j in expected)
                    stats["flat integer losses"] += sum((child, j) not in flat for *_, j in truth)
                    assert all((child, j) in projected for *_, j in expected)
                    if plant and plant[0] == child:
                        assert plant[1] in truth
                        stats["plants"] += 1
                    if not any((child, j) in projected for j in range(rows)):
                        assert not expected
                        continue
                    # Pad the half-width two panel to keep the row scale integral.
                    strong, got, swaps = decode(target, size, t, max(rows, radius), rows, stride)
                    got = {hit for hit in got if max(abs(hit[1]), abs(hit[2])) <= radius}
                    assert got <= expected
                    stats["fine reductions"] += 1
                    stats["swaps"] += swaps
                    if not strong:
                        stats["weak"] += 1
                        stats["rounding losses"] += len(expected-got)
                        got = scan(target, size, t, radius, rows, stride)
                    assert got == expected and exact(target, size, t, stride, got) == truth
                assert joint == reference
        print("groups", h, dict(stats))
        total.update(stats)
    print("all groups", dict(total))


def affine_checks():
    stats = Counter()
    for m, n, s, stride in product((4, 8, 16), (2, 4), (-3, 2), (1, 2)):
        d = n.bit_length()-1
        target = 23
        r = centered(inverse(s, target, 0, m), m)
        deriv = 12*r-1
        y_deriv = 3*(16*s+3)
        for bits in range(2*d+1):
            modulus = 2*m << bits
            step = 1 << (bits//2)

            def root(y, row):
                value = target+m*n*stride*row
                return 3*high_root(s+m*y, value, 0, m, modulus) % modulus

            for y, row in product(range(2*n), range(4)):
                base = y % step
                u = root(base, 0)
                coeff = deriv+4*m*u+(2*m*step if bits % 2 else 0)
                delta = 3*n*stride*row-(y_deriv+48*m*base)*(y-base)
                predicted = (u+pow(coeff, -1, modulus)*delta) % modulus
                actual = root(y, row)
                assert actual == predicted
                stats["affine values"] += 1
                for dy, dj in product(range(1, n+1), (0, 1)):
                    diff = root(y+2*dy, row+2*dj)-2*root(y+dy, row+dj)+actual
                    assert (diff % modulus == 0) == (dy % step == 0)
                    stats["triples"] += 1
                    stats["obstructions"] += bool(diff % modulus)
    print("affine", dict(stats))


def residues_in(start, end, residue, period):
    return range(start+(residue-start) % period, end, period)


def histogram(tiles, width, m, modulus, fixed, target, e, stats):
    """Index the ordinary integer values, without the inverse or the secant."""
    bins = defaultdict(list)
    for index, (left, bottom) in enumerate(tiles):
        by_value = defaultdict(list)
        for v in range(left, left+width):
            by_value[first(v, e) % fixed].append(v)
        for t in range(bottom, bottom+width):
            for v in by_value[(target-second(t)) % fixed]:
                label = (first(v, e)+second(t)) % modulus
                bins[label, t % m].append((index, v, t))
    counts = Counter()
    gaps = Counter()
    for label, s in product(range(target, modulus, fixed), range(m)):
        points = bins.get((label, s), ())
        counts[len(points)] += 1
        for i, v, t in points:
            for j, u, y in points:
                if (v, t) != (u, y):
                    assert (u-v) % m == 0 and (y-t) % m == 0
                    gaps[i, j, (u-v)//m, (y-t)//m] += 1
    stats["bins"] += sum(counts.values())
    stats["empty bins"] += counts[0]
    stats["off diagonal"] += sum(gaps.values())
    stats["cross tile"] += sum(val for (i, j, _, _), val in gaps.items() if i != j)
    stats["nonempty gaps"] += len(gaps)
    assert sum(gaps.values()) == sum(x*(x-1)*num for x, num in counts.items())
    return sum(x*num for x, num in counts.items()), gaps


def secant(t, delta, target, e, period):
    start = inverse(t, target, e, period)
    end = inverse(t+delta, target, e, period)
    denom = 6*(start+end)+6*e-1
    return -(16*t+3+8*delta)*pow(denom, -1, period) % period


def secant_origin(k, ell, m, target, e, period):
    g = two_part(ell)
    step = period//(4*g)
    t = 0
    bit = 1
    while bit < step:
        diff = ell*secant(t, m*ell, target, e, period)-k
        if diff % (8*g*bit):
            t += bit
        bit *= 2
    assert (ell*secant(t, m*ell, target, e, period)-k) % period == 0
    return t, step


def rotation_count(vrange, trange, origin, step, target, e, fixed, stats, gap=None):
    """Split a progression until the inverse function becomes affine modulo fixed."""
    scale = max(step, 1 << (fixed.bit_length()//2))
    period = fixed//scale
    slopes = Counter()
    total = 0
    for t0 in range(origin, origin+scale, step):
        v0 = inverse(t0, target, e, fixed)
        slope = -(16*t0+3)*pow(12*v0+6*e-1, -1, period) % period
        slopes[slope] += 1
        if gap:
            k, ell = gap
            g = two_part(ell)
            assert (slope*(ell//g)-k//g) % min(period, step) == 0
        rows = residues_in(*trange, t0, scale)
        for t in rows:
            v = (v0+slope*(t-t0)) % fixed
            assert v == inverse(t, target, e, fixed)
            total += len(residues_in(*vrange, v, fixed))
        stats["rotation terms"] += len(rows)
        stats["empty progressions"] += not rows
    assert max(slopes.values()) <= 8
    stats["split rotations"] += scale > step
    return total


def moment_panel(m, n, width, fixed, target, e, count, stats):
    modulus = 2*(m*n)**2
    period = modulus//m
    assert period <= fixed <= min(m*m, modulus)
    assert count*width//m <= period//4
    tiles = [(offset, -783+j*width) for j, offset in enumerate((123, -663, 123)[:count])]
    sites, pairs = histogram(tiles, width, m, modulus, fixed, target, e, stats)
    first_count = sum(rotation_count((left, left+width), (bottom, bottom+width),
                                     s, m, target, e, fixed, stats)
                      for left, bottom in tiles for s in range(m))
    assert first_count == sites
    if width % fixed == 0:
        assert first_count*fixed == count*width**2
    stats["sites"] += sites
    stats["panels"] += 1
    predicted = Counter()
    span = width//m
    for i, (v0, t0) in enumerate(tiles):
        for j, (v1, t1) in enumerate(tiles):
            delta = (t1-t0)//m
            for ell in range(delta-span+1, delta+span):
                if ell == 0:
                    continue
                g = two_part(ell)
                trange = max(t0, t1-m*ell), min(t0, t1-m*ell)+width
                residue = ell*secant(0, m*ell, target, e, period) % (4*g)
                first_k = (v1-v0-width)//m+1
                stop_k = -((v0-v1-width)//m)
                triangle = 0
                for k in residues_in(first_k, stop_k, residue, 4*g):
                    vrange = max(v0, v1-m*k), min(v0, v1-m*k)+width
                    triangle += vrange[1]-vrange[0]
                    origin, step = secant_origin(k, ell, m, target, e, period)
                    direct = 0
                    for t in residues_in(*trange, origin, step):
                        v = inverse(t, target, e, fixed)
                        direct += len(residues_in(*vrange, v, fixed))
                    rotated = rotation_count(vrange, trange, origin, step, target, e,
                                             fixed, stats, (k, ell))
                    assert rotated == direct
                    stats["eligible gaps"] += 1
                    stats["large gaps"] += 4*g > span
                    if direct:
                        predicted[i, j, k, ell] = direct
                if 4*g <= span:
                    assert 4*g*triangle == m*span**2
                    stats["triangles"] += 1
    assert predicted == pairs


def moment_checks():
    stats = Counter()
    for m, n, width, fixed in ((32, 2, 512, 256), (128, 1, 1024, 2048),
                               (128, 4, 2048, 8192), (128, 8, 2048, 16384)):
        for target, e, count in product((13, 116), (0, 1), (1, 3)):
            moment_panel(m, n, width, fixed, target, e, count, stats)
    print("moments", dict(stats))


def physical_checks():
    length = 166_096_399
    h = 110_730_990
    rho = length-h
    d = 50
    q = h+2-d
    assert q % 2 == 0 and 10+d+rho-q//2 == -2
    # Round 1/R and 2^w/R up separately. The larger w has 384 spare bits.
    slack = Fraction(1, 2**384)
    assert 3*(1+2*slack)+slack < 4
    assert Fraction(3, 2)*(1+2*slack)+slack < 2
    assert 9*7*(1+2*slack)**2 < 64
    assert 512*97 < 2**17
    assert h-2*rho-3*95 == -113
    assert 2*rho-h+320-1 == 147
    assert 320-rho < -384
    assert 2*h+1-(h-320) <= length-384
    for b, split, c, grouped in (
            (110_730_997, h, 27_682_440, 27_682_760),
            (166_096_015, h, 18_455_070, 18_455_390),
            (110_730_997, 88_584_834, 66_438_148, 0),
            (166_096_015, 99_657_794, 33_219_268, 0)):
        low = split-grouped
        width = length-c
        span = width-low
        parent = 2*split+1
        period = parent-low
        fixed = max(period, b)
        assert fixed <= 2*low and period <= fixed <= parent <= 2*(length+21)-63
        assert parent < length+width and period >= length-low+2
        assert low <= width and span+1 < 2**26 and c < 2**27
        assert 1+(fixed//2)*Fraction(7, 10) < 2**26
        assert c-3+2*width-low-parent == 144
        assert 80+period+fixed-2*width <= -176
        assert 32+period-width <= -176
        assert b-h <= rho-384 and q-1-d >= b-h
        assert max(b, h+321) <= length-384
        print("physical", b, split, "log2 m, X, PD/W², P/W",
              low, span, period+fixed-2*width, period-width)
    assert 4*(1+Fraction(4, 2**31)) < 8
    assert 32*4*2**52+8*48*75*14 < 2**62
    assert 8*48*75*(6*2**26+10) < 2**47
    assert 4*2**62+2**47*2*2**26+2**30 < 2**80
    assert 4*96+2**30 < 2**32
    assert -141+50+27+2 < -60


if __name__ == "__main__":
    group_checks()
    affine_checks()
    moment_checks()
    physical_checks()
