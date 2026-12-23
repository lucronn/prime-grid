"""Rational traces on dyadic address trees and full-label pole controls."""

from collections import Counter
from itertools import groupby, product
from math import comb, factorial, isqrt, prod
from random import Random

from flint import arb, ctx, fmpq, fmpq_mat, fmpz_poly

from prime_norm_half_jump import positive
from prime_norm_half_lottery_grades import direct, first, invert, second


X = fmpz_poly([0, 1])
ONE = fmpz_poly([1])


def nu(x):
    x = int(x)
    assert x
    return (x & -x).bit_length()-1


def normalize(poly):
    shift = min(nu(x) for x in poly if x)
    return fmpz_poly([int(x) >> shift for x in poly]), shift


def local_degree(poly):
    return max(j for j, value in enumerate(poly) if int(value) & 1)


def translate(poly, start, bits):
    return poly(start+X*2**bits)


def child(poly, digit):
    return normalize(translate(poly, digit, 1))[0]


def jump(poly, size, limit, stats):
    """Jump to a ball retaining all roots, using one divided derivative."""
    if limit < 2:
        return 0, 0
    loss = nu(size)
    center, depth = 0, 0
    current = poly
    while depth < min(limit, loss+1):
        digit = int(current[0]) & 1
        if int(current(digit)) % 2:
            return center, depth
        current = child(current, digit)
        stats["probe shifts"] += 1
        if local_degree(current) != size:
            return center, depth
        center += digit << depth
        depth += 1
    if depth == limit:
        return center, depth
    derivative = fmpz_poly([int(poly[i])*comb(i, size-1) for i in range(size-1, len(poly))])
    value = int(derivative(center))
    if value % 2**(2*loss+1):
        return center, depth
    slope = derivative.derivative()
    precision = depth
    while precision < limit:
        next_bits = min(limit, 2*precision-loss)
        modulus = 2**next_bits
        linear = int(slope(center))
        assert nu(linear) == loss
        step = (int(derivative(center)) >> loss)*pow(linear >> loss, -1, modulus)
        center = (center-step) % modulus
        precision = next_bits
        stats["Newton"] += 1
    shifted = translate(poly, center, 0)
    safe = min([limit]+[nu(shifted[i])//(size-i) for i in range(size) if shifted[i]])
    assert safe >= depth
    return center % 2**safe, safe


def value_mod(p, q, x, bits):
    denominator = int(q(x))
    power = denominator & -denominator
    numerator = int(p(x))
    assert power and numerator % power == 0
    return numerator//power*pow(denominator//power, -1, 2**bits) % 2**bits


def regular_sum(p, q, start, depth, h, bits, stats):
    """A nonroot child has reciprocal Taylor coefficients divisible by 2^j."""
    height = h-depth
    degree = p.degree()
    if height >= bits+(degree+1).bit_length()-1:
        stats["dropped"] += 1
        return 0
    count = min(2**height, degree+bits)
    row = [value_mod(p, q, start+(i << depth), bits) for i in range(count)]
    stats["samples"] += count
    result, index = 0, 1
    while row:
        result += row[0]*comb(2**height, index)
        index += 1
        row = [(v-u) % 2**bits for u, v in zip(row, row[1:])]
    return result % 2**bits


def trace(p, q, h, bits, stats, jumps=True):
    """Complete sum on canonical representatives, given an integral quotient."""
    assert p and q
    stop = h-bits-((p.degree()+1).bit_length()-1)
    primitive, _ = normalize(q)
    stack = [(0, 0, primitive)]
    result = 0
    active = Counter()
    while stack:
        start, depth, poly = stack.pop()
        stats["visited"] += 1
        if depth == h:
            result += value_mod(p, q, start, bits)
            stats["samples"] += 1
            continue
        size = local_degree(poly)
        if size:
            active[depth] += 1
            assert 2*active[depth] <= q.degree()
            if jumps:
                offset, levels = jump(poly, size, stop-depth, stats)
                if levels:
                    new, cost = normalize(translate(poly, offset, levels))
                    assert cost == size*levels and local_degree(new) == size
                    stack.append((start+(offset << depth), depth+levels, new))
                    stats["longest"] = max(stats["longest"], levels)
                    stats["skipped"] += levels-1
                    continue
        for digit in (0, 1):
            origin = start+(digit << depth)
            if int(poly(digit)) % 2:
                result += regular_sum(p, q, origin, depth+1, h, bits, stats)
            else:
                stack.append((origin, depth+1, child(poly, digit)))
    return result % 2**bits


def kernel(expression, depth):
    power = ONE*2**(2*depth-1)
    return power, power+expression**2


def inputs(h, rng):
    center = rng.randrange(-2**h, 2**h)
    z = X-center
    p, q = kernel(z, h)
    yield p, q
    yield p*32, q*32
    yield z*2**(h-1), q
    yield p*p, q*q
    yield ONE, ONE
    yield 1+X**2, 1+X+X**2
    yield 1+X, 1+2*X**4
    for degree in (0, 2, 6):
        num = prod((X-j for j in range(degree)), start=ONE)
        yield num, (1+2*X)*factorial(degree)
    for gap in (0, h//2, h+2):
        r, s = kernel(z+2**gap, h+1)
        yield p*s-r*q, q*s
    # Same disk until the roots split into two still-inseparable pairs.
    r, s = kernel(z-2**(h//2), h+2)
    yield p*s+r*q, q*s*(1+4*X)


def local_checks():
    rng = Random(172)
    fast, plain, counts = Counter(), Counter(), Counter()
    for h in range(1, 11):
        for p, q in inputs(h, rng):
            total = sum(value_mod(p, q, x, 8) for x in range(2**h))
            for bits in (1, 2, 4, 8):
                prediction = trace(p, q, h, bits, fast)
                assert prediction == trace(p, q, h, bits, plain, False)
                assert prediction == total % 2**bits
                counts["traces"] += 1
        p, q = kernel(X, h+1)
        first_period = sum(value_mod(p, q, x, 1) for x in range(2**h))
        next_period = sum(value_mod(p, q, x+2**h, 1) for x in range(2**h))
        assert first_period == 1 and next_period == 0
        counts["changes"] += 1
    print("local", dict(counts), "jumps", dict(fast), "unit", dict(plain))


def long_checks():
    rng = Random(172)
    for h in (32, 127, 511, 2048):
        stats = Counter()
        c = rng.getrandbits(h)
        x = X-c
        p, q = kernel(x, h)
        assert trace(p, q, h, 1, stats) == 1
        assert nu(q.resultant(p)) == 4*(h-1)+2
        linear = x*2**(h-1)
        assert trace(linear, q, h+1, 1, stats) == 1
        assert nu(q.resultant(linear)) == 4*(h-1)+1
        # Three residue classes, including a tight pair and a distant singleton.
        terms = [kernel(x-offset, h) for offset in (0, 2**(h//2), 3)]
        denominator = prod(s for _, s in terms)
        numerator = sum((r*prod(t for _, t in terms if t != s) for r, s in terms), start=ONE*0)
        assert trace(numerator, denominator, h, 1, stats) == 1
        assert stats["longest"] >= h-2
        print("long", h, dict(stats))


def candidates(poly, h, stats):
    """Independent low-digit lift for the addresses predicted by a curve."""
    pending = [(0, 0, poly, h)]
    matches = set()
    while pending:
        start, depth, local, remaining = pending.pop()
        stats["root nodes"] += 1
        local, cost = normalize(local)
        if cost >= remaining:
            matches.update(range(start, 2**h, 2**depth))
            continue
        for digit in (0, 1):
            if not int(local(digit)) % 2:
                pending.append((start+(digit << depth), depth+1,
                                translate(local, digit, 1), remaining-cost))
    return matches


def signed_panels():
    rng = Random(172)
    for h in (5, 7, 9):
        targets = rng.sample(range(2**(2*h-2), 2**(2*h-1)), 64)
        ref = positive(96*max(targets)+31)
        totals = Counter(width=h)
        results = [Counter() for _ in range(5)]
        for target in targets:
            all_hits = 0
            for e in (0, 1):
                truth = {(v, t) for v, t, _ in direct(e, target, 1, 1)}
                assert all(-2**(h-1) <= min(v, t) <= max(v, t) < 2**(h-1) for v, t in truth)
                all_hits += len(truth)
                true_low = {v % 2**h for v, _ in truth}
                assert len(true_low) == len(truth)
                for v in true_low:
                    p, q = kernel(X-v, h)
                    assert trace(p, q, h, 1, totals) == 1
                for i, curve in enumerate((ONE*0, 2*X, 2*X**2, target-2*X, X)):
                    equation = first(X, e)+second(curve)-target
                    p, q = kernel(equation, h)
                    roots = candidates(equation, h, totals)
                    brute = {v for v in range(2**h) if int(equation(v)) % 2**h == 0}
                    assert roots == brute
                    assert trace(p, q, h, 1, totals) == len(roots) % 2
                    if i < 4:
                        assert len(roots) == 1
                    accepted = set()
                    for v in roots:
                        t = invert(target-first(v, e), 2**h)
                        v, t = ((z+2**(h-1)) % 2**h-2**(h-1) for z in (v, t))
                        if first(v, e)+second(t) == target:
                            accepted.add((v, t))
                    assert accepted == {(v, t) for v, t in truth if v % 2**h in roots}
                    results[i]["predicted"] += len(roots)
                    results[i]["exact"] += len(accepted)
                    results[i]["missed"] += len(truth-accepted)
            assert ref[96*target+31] == all_hits
            totals["hits"] += all_hits
            totals["odd"] += all_hits % 2
        print("signed", h, dict(totals), [dict(row) for row in results])


def restricted_coefficients(poly, x, y, level):
    """Exact coefficients on a bivariate residue square."""
    result = Counter()
    for (i, j), value in poly.items():
        for u, v in product(range(i+1), range(j+1)):
            scale = comb(i, u)*comb(j, v)*x**(i-u)*y**(j-v)
            result[u, v] += (value*scale) << (level*(u+v))
    return {key: value for key, value in result.items() if value}


def reduced_degree(poly):
    low = min(nu(c) for c in poly.values() if c)
    return max(sum(key) for key, value in poly.items() if value and nu(value) == low)


def square_checks():
    rng, stats = Random(172), Counter()
    examples = [{(0, 0): 16}, {(1, 0): 8}, {(1, 1): 1, (0, 1): -3},
                {(2, 0): 1, (1, 1): -2, (0, 2): 1},
                {(0, 2): 1, (0, 1): 1, (0, 0): 1}]
    for _ in range(6):
        examples.append({(i, j): 4*rng.randrange(-8, 9)
                         for i in range(4) for j in range(4-i)})
    for poly in examples:
        current = {(0, 0): reduced_degree(poly)}
        for level in range(5):
            squares = {}
            for (x, y), degree in current.items():
                weight = 0
                for u, v in product((0, 1), repeat=2):
                    a, b = x+(u << level), y+(v << level)
                    child_degree = reduced_degree(restricted_coefficients(poly, a, b, level+1))
                    squares[a, b] = child_degree
                    weight += child_degree
                assert weight <= 2*degree
                stats["multiplicities"] += 1
            assert sum(squares.values()) <= reduced_degree(poly)*2**(level+1)
            current = squares
    print("bivariate cells", dict(stats))


def phase_checks(b, s, e, stats):
    base, scale = 2**b, 2**s
    initial = invert(23-first(1, e), base*scale)
    lifts = [invert(23-first(1+scale*x, e), base*scale) for x in range(base)]
    assert all((t-initial) % scale == 0 for t in lifts)
    values = [(t-initial)//scale % base for t in lifts]
    assert sorted(values) == list(range(base))
    for u, j, sign in product(range(1, base), range(b), (1, -1)):
        w = sign*2**j
        for x in (0, 1, base-1):
            delta = (values[(x+u+w) % base]-values[(x+u) % base]
                     -values[(x+w) % base]+values[x]) % base
            assert (nu(delta) if delta else b) == min(b, s+2+nu(u)+j)
            stats["mixed"] += 1
    for level in range(1, b+1):
        size = 2**level
        alignment = min(level, s+2)
        step = 2**(level-alignment)
        direction = values[step]//step
        for shift in range(size):
            diffs = [(values[(x+shift) % size]-values[x]) % size for x in range(size)]
            if shift % step:
                hist = Counter(diffs)
                assert all(hist[j] == hist[j+size//2] for j in range(size//2))
            else:
                assert all(t == direction*shift % size for t in diffs)
            stats["correlations"] += 1
        for u, w in product(range(size), repeat=2):
            if not (u | w) & 1:
                continue
            counts = [0]*(size//2)
            for x in range(size):
                phase = (u*x+w*values[x]) % size
                counts[phase % (size//2)] += 1 if phase < size//2 else -1
            allowed = w % 2 == 1 and (u+w*direction) % 2**alignment == 0
            assert any(counts) == allowed
            stats["frequencies"] += 1


def rectangles():
    stats = Counter()
    for b, s, e in product(range(3, 7), range(1, 5), (0, 1)):
        base, scale = 2**b, 2**s
        phase_checks(b, s, e, stats)
        for width in (base//2, base, 2*base):
            interval = range(-width//2, width//2)
            actual = Counter()
            for v, t in product(interval, repeat=2):
                anchor, rem = divmod(first(v, e)+second(t)-23, base)
                if not rem:
                    actual[anchor % scale, v % scale] += 1
            length = (width+scale-1)//scale
            for anchor, address in product(range(scale), repeat=2):
                total = 0
                for v in interval:
                    if v % scale == address:
                        t = invert(23+base*anchor-first(v, e), base*scale)
                        total += int((t+width//2) % (base*scale) < width)
                assert total == actual[anchor, address]
                # Use the finite geometric majorant from the Fourier proof.
                error = 0
                for level in range(1, b+1):
                    line = min(2**level, 2*length/base+(b+1)*2**(level-b-min(level, s+2)))
                    error += (b+1)*2**level*line*min(1, 2**((s+2-level)/2))
                assert total <= length*length/base+error
                stats["rectangles"] += 1
    print("address checks", dict(stats))


def access_checks():
    stats = Counter()
    for h in range(1, 9):
        size = 2**h
        for anchor in range(2*size):
            p, q = kernel(X-anchor, h+1)
            assert trace(p, q, h, 1, stats) == int(anchor < size)
            assert trace(p, q(X+size), h, 1, stats) == int(anchor >= size)
            p, q = kernel(X-anchor, h)
            assert trace(p, q, h, 2, stats) == (3 if anchor < size else 1)
            stats["outside digit"] += 1
    print("representatives", dict(stats))


def radical_checks():
    """Force a long initial cancellation, then test the tail recurrence."""
    stats = Counter()
    for number, degree, b in product((1, 2, 3), range(4), (3, 6)):
        roots = [16*j+3 for j in range(number)]
        scale = 2**(b+5)
        order = number*(degree+1)
        last = degree+order
        count = 2*last+9
        weights = [fmpq(1)]
        for k in range(1, count):
            weights.append(weights[-1]*scale*(3-2*k)/(2*k))
        columns = [[fmpq(int(i == j)) for i in range(count)] for j in range(degree+1)]
        for root in roots:
            series = [weights[k]*root/root**(2*k) for k in range(count)]
            for k in range(count):
                assert sum(series[i]*series[k-i] for i in range(k+1)) == (root**2, scale, 0)[min(k, 2)]
            columns.extend([[fmpq(0)]*j+series[:count-j] for j in range(degree+1)])
        rows = list(map(list, zip(*columns)))
        inverse = fmpq_mat(rows[:last+1]).inv()
        vector = [inverse[i, last] for i in range(last+1)]
        coeff = [sum(x*y for x, y in zip(row, vector)) for row in rows]
        assert coeff[:last+1] == [0]*last+[1]
        assert all(nu(x.numerator) > nu(x.denominator) for x in coeff[last+1:] if x)
        recurrence = prod((root*root*X-1)**(degree+1) for root in roots)
        sequence = []
        for k in range(degree+1, count):
            unit = prod(3-2*k+2*i for i in range(degree))
            value = coeff[k]*unit/weights[k]
            sequence.append(value)
            if value:
                assert (nu(coeff[k].numerator)-nu(coeff[k].denominator)
                        == (b+3)*k+k.bit_count()+nu(value.numerator)-nu(value.denominator))
        for i in range(len(sequence)-order):
            assert sum(x*sequence[i+j] for j, x in enumerate(recurrence)) == 0
            stats["recurrences"] += 1
        # A separate inverse square-root expansion cancels the entire
        # final radical after multiplication by its linear radicand.
        reciprocal = [fmpq(1, roots[-1])]
        for k in range(1, count):
            reciprocal.append(reciprocal[-1]*scale*(1-2*k)/(2*k*roots[-1]**2))
        for k, c in enumerate(reciprocal):
            recovered = c*roots[-1]**2+(scale*reciprocal[k-1] if k else 0)
            assert recovered == series[k]
            stats["zero sum terms"] += 1
        stats["maximal cancellations"] += 1
    print("radicals", dict(stats))


def unit_bits(x, bits):
    if not x:
        return None
    shift = nu(x)
    return shift, (x >> shift) % 2**bits


def prefix_checks():
    """Compare vertical content forecasts with every extension on small grids."""
    stats = Counter()
    for b in (3, 6):
        base = 2**b
        origin = 41
        t0 = invert(origin, base*2**12)
        anchor = (16*t0+3)*X+8*base*X**2
        for level, bits in product(range(4, 9), (1, 2, 3)):
            initial = level-bits+1
            low = 2**initial
            for poly in (1+2*X, (X-13)**3, (X-3)**2+128, (anchor-5)*(X+7)):
                exceptional = set()
                for u in range(low):
                    piece, _ = normalize(translate(poly, u, initial))
                    if local_degree(piece):
                        exceptional.add(u)
                assert len(exceptional) <= poly.degree()
                groups = {}
                for x in range(2**(level+3)):
                    if x % low in exceptional:
                        continue
                    a = int(anchor(x)) % 2**level
                    value = unit_bits(int(poly(x)), bits)
                    assert groups.setdefault(a, value) == value
                    stats["vertical"] += 1
    print("unit prefixes", dict(stats))


def window_trace(h, anchor, bits, stats):
    x = anchor-X
    return trace(x*2**(h-1), x*x+2**(2*h-1), h, bits, stats)


def recover_word(h, low, bits, answer, stats):
    """Recover the high word by doubling the precision of a unit secant."""
    word = 1-(answer & 1)
    precision = 1
    while precision < bits:
        next_bits = min(2*precision, bits)
        origin = low+(word << h)
        current = window_trace(h, origin, next_bits, stats)
        other = window_trace(h, origin+2**(h+precision), next_bits, stats)
        assert (answer-current) % 2**precision == 0
        assert nu(other-current) == precision
        slope = (other-current) >> precision
        word = (word+(answer-current)*pow(slope, -1, 2**next_bits)) % 2**next_bits
        precision = next_bits
        stats["secants"] += 1
    return word


def word_checks():
    rng, stats = Random(172), Counter()
    tables = {}
    for h in range(1, 9):
        width = 2**h
        p, q = X*2**(h-1), X**2+2**(2*h-1)
        terms = {i: value_mod(p, q, i, 16) for i in range(-5*width, 4*width)}
        table = {a: sum(terms[a-j] for j in range(width)) % 65536 for a in range(-4*width, 4*width)}
        tables[h] = table
        for a, value in table.items():
            assert value % 2 == 1-(a//width % 2)
            for bits in range(1, 13):
                keep = min(h, max(1, bits//2))
                shorter = tables[keep][a >> (h-keep)]
                assert (value-shorter) % 2**bits == 0
                stats["windows"] += 1
            if a % width == 0 or a//width == -2:
                assert window_trace(h, a, 16, stats) == value
                stats["full sums"] += 1
        for low in range(width):
            for u, v in product(range(-4, 4), repeat=2):
                if u < v:
                    assert nu(table[low+u*width]-table[low+v*width]) == nu(u-v)
                    stats["isometries"] += 1
            if low:
                assert nu(table[low]-table[low-1]) == 2*(h-nu(low))-1
                stats["sharp boundaries"] += 1
    for bits in (16, 32, 64, 128):
        keep = bits//2
        high = rng.getrandbits(bits)-2**(bits-1)
        head = rng.getrandbits(keep)
        expected = window_trace(keep, head+(high << keep), bits, stats)
        assert recover_word(keep, head, bits, expected, stats) == high % 2**bits
        for h in (keep+9, 2048):
            low = (head << (h-keep))+rng.getrandbits(h-keep)
            assert window_trace(h, low+(high << h), bits, stats) == expected
            stats["long windows"] += 1
    print("word extraction", dict(stats))


def real_cuts():
    """Check disjoint angle sweeps by exact oriented areas in the norm basis."""
    def rotate(x, y, j):
        real, imag = 1-48*j*j, 8*j
        return real*x-3*imag*y, imag*x+real*y

    def orientation(left, right):
        return left[0]*right[1]-left[1]*right[0]

    stats = Counter()
    for h in range(1, 9):
        k = 2*h+72
        size = 2**h
        lower = 2**(k-17)
        assert k-23 > 2*h+2
        for j in range(size-1):
            # The angle derivative decreases, so bound it at the right endpoint.
            assert 3*(32*size*size)**2 > (1+48*(j+1)**2)**2
            stats["gaps"] += 1
        for e, sign in product((0, 1), (1, -1)):
            x = 12*e-2
            heights = [sign*m*lower//8 for m in (5, 6, 7)]
            assert all(lower**2 < x*x+3*y*y < 4*lower**2 for y in heights)
            sweeps = []
            for j in range(size):
                left, middle, right = [rotate(x, y, j) for y in heights]
                if orientation(left, right) < 0:
                    left, right = right, left
                assert orientation(left, middle) > 0 and orientation(middle, right) > 0
                if sweeps:
                    assert orientation(sweeps[-1][2], left) > 0
                sweeps.append((left, middle, right))
            # The ordered arcs occupy less than a half circle, including the seam.
            assert orientation(sweeps[0][0], sweeps[-1][2]) > 0
            for _, boundary, _ in sweeps:
                matches = sum(orientation(left, boundary) >= 0 and orientation(boundary, right) >= 0
                              for left, _, right in sweeps)
                assert matches == 1
                stats["planted directions"] += 1
        d = k-23
        count = 2**(2*k-59-d)
        first_label = 96*(401408*2**(2*k-59)+(2**(d-5)-1)//3)+31
        step = 6*2**d
        last_label = first_label+step*(count-1)
        assert lower**2 < first_label < last_label < 4*lower**2
        assert step < 48*lower
        for e in (0, 1):
            endpoints = [(isqrt(n)+2-12*e)//24 for n in (first_label, last_label)]
            assert endpoints[1]-endpoints[0] > 2**(k-47)
            stats["repeated cuts"] += 1
    print("real cuts", dict(stats))


def endpoint_checks():
    """Group by the complete observed endpoint vector and inspect every fiber."""
    stats = Counter()
    for k in (14, 16, 18):
        size = 2**(k-5)
        radius = 2**(k-1)+1
        step = 6*size
        span = (step*(size-1)+48*radius-1)//(48*radius)
        vectors = []
        for a in range(size):
            values = []
            for row, slot in product(range(3), range(4)):
                root = isqrt(radius**2+step*(a+3*row+17*slot))
                values.extend(((root+2)//24, (root-10)//24))
            vectors.append(tuple(values))
        stats["anchors"] += size
        assert all(0 <= y-x <= span for x, y in zip(vectors[0], vectors[-1]))
        for high in (0, 3):
            def observation(a):
                return a >> (k-5-high), vectors[a]

            seen = set()
            for key, group in groupby(range(size), observation):
                assert key not in seen
                seen.add(key)
                interval = list(group)
                assert interval[-1]+1-interval[0] == len(interval)
                for low, odd in product((1, 3), (1, 5)):
                    width = (1 << low)*odd
                    histogram = Counter((a % (1 << low), a % odd) for a in interval)
                    quot, rem = divmod(len(interval), width)
                    assert len(histogram) == min(len(interval), width)
                    assert max(histogram.values()) == quot+int(rem > 0)
                    assert min(histogram.values()) == max(1, quot)
                    assert sum(count == quot+1 for count in histogram.values()) == rem
                    stats["prefix partitions"] += 1
            assert len(seen) <= len(vectors[0])*span+2**high
            stats["intervals"] += len(seen)
    print("raw endpoints", dict(stats))


def physical():
    k = 166_096_420
    low = 55_365_404
    for b in (110_730_997, 166_096_015):
        length = k-19-low
        delta = k-19-b
        main = 2*length-b
        error = 64+delta+(b-low)/2
        if length == b:
            assert delta == low
        else:
            assert main-error > 220
            assert 32*(b+1)**2 < 2**64
        assert main+low-(2*k-63-b) == 25-low
        print("cell", b, "main", main, "log error", error if length < b else "exact")
    assert 53+128-low == -55_365_223
    screen_bits = 2**23+23
    log_cutoff = arb(2**22+1).log()
    inflation = arb("1.782")*log_cutoff*(1+1/(2*log_cutoff**2))
    assert inflation < arb("27.24")
    for word, low_bits, odd_bits, product_bound, target in (
        (221_461_780, 20_000_000, screen_bits, inflation, "0.000004"),
        (166_096_762, 128, 0, arb(3), "0.06"),
    ):
        remaining = word-(k-18)-66-low_bits-odd_bits
        ceiling = 2*product_bound/(remaining*arb(2).log())+arb(2)**(-65)
        assert ceiling < arb(target)
        print("raw bound", word, "remaining", remaining, "upper", ceiling)
    shared = 83_048_210+132
    assert shared+1_000_000-90_000_000 < -5_951_650
    h = 83_048_174
    assert k-23 > 2*h+2
    assert 166_096_762-2*(h+132) == 150
    assert 6/(150*arb(2).log())+arb(2)**(-60) < arb("0.0578")
    # Only exponents of degrees are needed: D=2^(h+25), J=2^h.
    leading = 2*h+25
    assert leading == 166_096_373
    assert leading+1+40 == 166_096_414
    assert 2*(110_730_997+3) > leading+1
    assert leading+41+1_000_000-168_000_000 < -903_580
    cases = [(221_461_780, 90_000_000), (166_096_762, 90_000_000),
             (221_461_780, 168_000_000)]
    for word, revealed in cases:
        remaining = word-revealed-screen_bits-20_000_000-1
        ceiling = 2*inflation/(remaining*arb(2).log())+arb(2)**(-60)
        proposals = ((arb(1)/2)/ceiling).ceil().unique_fmpz()
        print("BT", word, revealed, "remaining", remaining, "upper", ceiling, "proposals", proposals)
    for beta in (64, 128, 256, 266):
        remaining = 166_096_762-(leading+41+beta+64)
        ceiling = 6/(remaining*arb(2).log())+arb(2)**(-60)
        assert remaining == 284-beta and ceiling < arb(1)/2
        print("bare deep", beta, remaining, "upper", ceiling)


if __name__ == "__main__":
    with ctx.workprec(128):
        local_checks()
        long_checks()
        signed_panels()
        square_checks()
        rectangles()
        access_checks()
        radical_checks()
        prefix_checks()
        word_checks()
        real_cuts()
        endpoint_checks()
        physical()
