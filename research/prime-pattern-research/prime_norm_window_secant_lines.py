"""Two full-congruence filters for the rounded top root at consecutive v."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from random import Random

from flint import fmpz_mat

from pell import floor_sum
from prime_norm_window_secants import Arc, secant
from prime_norm_window_strips import b, f


def dyadic_line(x, v, p, q, target, bits, start, stop):
    """All line parameters in [start,stop) passing the power of two."""
    assert gcd(p, q) == 1 and 0 < stop-start <= 1 << ((bits+1)//2)
    a = 2*p*p + 9*q*q
    linear = (4*x+1)*p + (18*v-2)*q
    constant = f(x) + b(v) - target
    modulus = 1 << bits
    if p % 2:
        roots = [0]
        for j in range(bits):
            step = 1 << j
            roots = [t for z in roots for t in (z, z+step)
                     if (a*t*t+linear*t+constant) % (2*step) == 0]
        period = modulus
    else:
        inverse = pow(a, -1, modulus)
        shift = (linear//2 * inverse) % modulus
        square = (shift*shift - constant*inverse) % modulus
        if square == 0:
            period = 1 << ((bits+1)//2)
            roots = [-shift]
        else:
            order = (square & -square).bit_length()-1
            if order % 2:
                return
            unit = square >> order
            roots = [1]
            for j in range(1, bits-order):
                step = 1 << j
                roots = [t for z in roots for t in (z, z+step)
                         if (t*t-unit) % (2*step) == 0]
            roots = [(z << (order//2)) - shift for z in roots]
            period = 1 << (bits-order//2)
    assert len(roots) <= 4 and stop-start <= period
    for z in roots:
        candidate = start + (z-start) % period
        if candidate < stop:
            yield candidate


def slope_step(slope, den, limit):
    """First convergent with |q*slope/den-p| <= 1/limit."""
    a, b1 = slope, den
    p0, p, q0, q = 0, 1, 1, 0
    while True:
        k, rem = divmod(a, b1)
        p0, p = p, p0+k*p
        q0, q = q, q0+k*q
        if limit * abs(q*slope-p*den) <= den:
            assert 1 <= q <= limit
            return p, q
        a, b1 = b1, rem


def affine_lines(den, base, slope, h):
    """Yield residue, constant x, vector and half-open parameter range."""
    limit = isqrt(h-1)+1
    p, q = slope_step(slope, den, limit)
    drift = q*slope - den*p
    for r in range(q):
        intercept = base + slope*r
        start, size = 0, (h-r+q-1)//q
        while start < size:
            x = (intercept+drift*start)//den
            stop = size
            if drift > 0:
                stop = min(stop, ((x+1)*den-1-intercept)//drift+1)
            if drift < 0:
                stop = min(stop, (intercept-x*den)//(-drift)+1)
            assert stop > start
            yield r, x, p, q, start, stop
            start = stop


def line_filter(graph, h, v0, target, bits, stats):
    den, base, slope, _, _ = graph
    count = 0
    for r, x, p, q, start, stop in affine_lines(den, base, slope, h):
        count += 1
        for z in dyadic_line(x, v0+r, p, q, target, bits, start, stop):
            yield r+q*z, x+p*z
    assert count <= 3*(isqrt(h-1)+1)
    stats["line pieces"] += count


def corrected_line(graph, v0, target, bits):
    den, base, slope, correction, _ = graph
    first, q = correction.start, correction.step
    count = (correction.stop-first+q-1)//q
    if not count:
        return
    x = (base+slope*first)//den+1
    if count == 1:
        if (f(x)+b(v0+first)-target) % (1 << bits) == 0:
            yield first, x
        return
    p = (base+slope*(first+q))//den+1-x
    for z in dyadic_line(x, v0+first, p, q, target, bits, 0, count):
        yield first+q*z, x+p*z


def bezout(a, b1):
    """A primitive pair for a possibly signed equation."""
    g = gcd(a, b1)
    if not a:
        return g, 0, b1//g
    y = pow(b1//g, -1, abs(a)//g)
    return g, (g-b1*y)//a, y


def parameterize(normal, level):
    """Return (constant, s coefficient, t coefficient) for each coordinate."""
    m, n, k = normal
    if m == n == 0:
        assert abs(k) == 1
        return (0, 1, 0), (0, 0, 1), (level*k, 0, 0)
    g, u, v = bezout(m, n)
    one, a, c = bezout(g, k)
    assert one == 1
    return (u*a*level, n//g, -u*k), (v*a*level, -m//g, -v*k), (c*level, 0, g)


def value_at(t):
    return lambda line: Fraction(line[0]*t+line[1], line[2])


def polygon(strips):
    """List all integer (s,t) in a bounded intersection of affine strips."""
    lower, upper = [], []
    lo, hi = -float("inf"), float("inf")
    for (constant, a, d), bound in strips:
        for x, y, z in ((a, d, bound-constant), (-a, -d, constant)):
            if x > 0:
                upper.append((-y, z, x))
            elif x < 0:
                lower.append((y, -z, -x))
            elif y > 0:
                hi = min(hi, z//y)
            elif y < 0:
                lo = max(lo, -(z//(-y)))
            elif z < 0:
                return

    # Eliminate s by requiring every real lower bound <= every upper bound.
    for (a, c, d), (e, f1, g) in product(lower, upper):
        slope, offset = a*g-e*d, f1*d-c*g
        if slope > 0:
            hi = min(hi, offset//slope)
        elif slope < 0:
            lo = max(lo, -(offset//(-slope)))
        elif offset < 0:
            return
    if lo > hi:
        return
    assert isinstance(lo, int) and isinstance(hi, int)
    cuts = {lo, hi+1}
    for sides in (lower, upper):
        for (a, c, d), (e, f1, g) in combinations(sides, 2):
            slope = a*g-e*d
            if slope:
                cross = (f1*d-c*g)//slope
                if lo <= cross <= hi:
                    cuts.update((cross, cross+1))

    edges = sorted(cuts)
    for left, right in zip(edges, edges[1:]):
        a, c, d = max(lower, key=value_at(left))
        e, f1, g = min(upper, key=value_at(left))
        pending = [(left, right)]
        while pending:
            start, stop = pending.pop()
            size = stop-start
            count = (size + floor_sum(size, g, e, e*start+f1)
                     + floor_sum(size, d, -a, -a*start-c))
            assert count >= 0
            if not count:
                continue
            if size == 1:
                first = -((-a*start-c)//d)
                for s in range(first, first+count):
                    yield s, start
            else:
                middle = (start+stop)//2
                pending.extend(((middle, stop), (start, middle)))


def slab(den, residual, slope, size, x, v, target, step, stats):
    """All relaxed triples (column offset, normal offset, unrestricted rank)."""
    width = 32*size**2
    assert step > 216*size*width
    a, d, c = 4*x+1, 18*v-2, target-f(x)-b(v)
    scale = step*den
    dual = fmpz_mat([[size*scale, 0, 0], [size*slope*step, -scale, 0],
                     [size*(slope*a+den*d), -den*a, den*width]])
    rows, transform = dual.lll(transform=True)
    short = list(map(int, rows.tolist()[0]))
    normal = list(map(int, transform.tolist()[0]))
    assert rows == transform*dual and abs(transform.det()) == 1
    assert sum(map(abs, short)) < scale
    _, n, k = normal
    offset = -(step*n+a*k)*residual+den*k*c
    low = -((offset-sum(min(z, 0) for z in short))//scale)
    high = (sum(max(z, 0) for z in short)-offset)//scale
    assert high <= low
    if low != high:
        return
    stats["planes"] += 1
    j, w, z = parameterize(normal, low)
    second = tuple(slope*u-den*y for u, y in zip(j, w))
    third = tuple(step*t-d*u-a*y for t, u, y in zip(z, j, w))
    strips = [(j, size-1), ((second[0]+residual, *second[1:]), den-1),
              ((third[0]+c, *third[1:]), width)]
    for s, t in polygon(strips):
        yield tuple(h0+h1*s+h2*t for h0, h1, h2 in (j, w, z))


def slab_filter(graph, h, v0, target, step, stats):
    """Stream every relaxed baseline point with its candidate rank."""
    den, base, slope, _, _ = graph
    size = 1 << ((step.bit_length()-1-13)//3)
    assert abs(slope) <= 2*den and h % size == 0
    for start in range(0, h, size):
        x, residual = divmod(base+slope*start, den)
        v = v0+start
        stats["slabs"] += 1
        count = 0
        for j, w, z in slab(den, residual, slope, size, x, v, target, step, stats):
            count += 1
            yield start+j, x+w, z
        stats["relaxed"] += count
        stats["max relaxed"] = max(stats["max relaxed"], count)


def direct_controls():
    stats = Counter()
    for bits in range(1, 12):
        size = 1 << ((bits+1)//2)
        for p, q in ((0, 1), (-1, 2), (-2, 3), (3, 5), (4, 3), (-7, 8)):
            for target in range(-5, 36):
                actual = list(dyadic_line(3, -1, p, q, target, bits, -size//2, size//2))
                expected = [z for z in range(-size//2, size//2)
                            if (f(3+p*z)+b(-1+q*z)-target) % (1 << bits) == 0]
                assert sorted(actual) == expected
                stats["lines"] += 1
                stats["even step"] += p % 2 == 0
    print("dyadic roots", dict(stats))


def block_controls():
    stats, rng = Counter(), Random(270)
    for r, odd, case, repeat in product((19, 21, 25, 27, 31, 33), (5, 7, 25),
                                         ("point", "shift", "odd", "slope"), range(2)):
        scale = 1 << r
        h = 1 << ((r-4)//3)
        bits = 2*(h.bit_length()-1)+2
        step = odd << bits
        start = h*rng.randrange(scale//(128*h))
        column = rng.randrange(h)
        arc = Arc(scale, (scale*scale*101//100+54)//72+17, length=1)
        x = arc.root(start+column)
        if case == "slope":
            start = (scale//104-scale//128)//h*h
            column = repeat
            x = 9*arc.ordinate(start+column)-1
        offset = {"point": 0, "shift": step, "odd": 1 << bits, "slope": step}[case]
        target = f(x)+b(arc.ordinate(start+column))+offset
        arc = Arc(scale, target, length=1)
        v0 = arc.ordinate(start)
        graph = secant(arc, start, h)
        den, base, slope, correction, _ = graph
        raw = [(base+slope*i)//den for i in range(h)]
        truth = [arc.root(start+i) for i in range(h)]
        assert [x+(i in correction) for i, x in enumerate(raw)] == truth
        expected = {(i, x) for i, x in enumerate(truth) if (f(x)+b(v0+i)-target) % step == 0}
        baseline = {(i, x) for i, x in enumerate(raw) if (f(x)+b(v0+i)-target) % step == 0}
        lines = list(line_filter(graph, h, v0, target, bits, stats))
        assert len(lines) == len(set(lines))
        assert set(lines) == {(i, x) for i, x in enumerate(raw)
                              if (f(x)+b(v0+i)-target) % (1 << bits) == 0}
        passed = {(i, x) for i, x in lines if (f(x)+b(v0+i)-target) % step == 0}
        triples = list(slab_filter(graph, h, v0, target, step, stats))
        # Independently check the entire relaxed list, including rejected triples.
        size = 1 << ((step.bit_length()-1-13)//3)
        relaxed = []
        for i, x in enumerate(raw):
            w = x - raw[i-i % size]
            linear = f(x) + b(v0+i) - 2*w*w - 9*(i % size)**2
            neg_z, slack = divmod(target-linear, step)
            if slack <= 32*size**2:
                relaxed.append((i, x, -neg_z))
        assert sorted(triples) == relaxed
        slabs = []
        for i, x, z in triples:
            error = f(x)+b(v0+i)-target-step*z
            assert abs(error) <= 32*size**2
            if error == 0:
                slabs.append((i, x))
        assert len(slabs) == len(set(slabs)) and set(slabs) == passed == baseline
        fixes = {(i, x) for i, x in corrected_line(graph, v0, target, bits)
                 if (f(x)+b(v0+i)-target) % step == 0}
        assert {(i, x) for i, x in passed if i not in correction} | fixes == expected
        stats["blocks"] += 1
        stats["multi correction"] += len(correction) >= 2
        stats["columns"] += h
        stats["baseline hits"] += len(baseline)
        stats["full hits"] += len(expected)
        stats["off top"] += sum(f(x)+b(v0+i) != target for i, x in expected)
        stats["wrong without odd"] += len(lines)-len(passed)
        stats["wrong without corrections"] += len(expected ^ baseline)
    assert all(stats[k] for k in ("wrong without odd", "wrong without corrections",
                                  "off top", "multi correction"))
    assert stats["max relaxed"] > 1
    print("step-one blocks", dict(stats))


def physical():
    r, power = 166096404, 110730963
    length = (r-4)//3
    assert 3*length+6 == r and 2*length < power
    for wheel in (48116051, 49116054):
        size = (power+wheel-13)//3
        assert power+wheel-3*size >= 13 and wheel < 2*size
        print("log2 block, subblock, subblocks, whole arc",
              length, size, length-size, r-7-size)


if __name__ == "__main__":
    physical()
    direct_controls()
    block_controls()
