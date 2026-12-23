"""Dyadic diagonal sections, folded high lifts and two reflection walks."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import gcd
from statistics import median
from time import process_time_ns

from pell import floor_sum
from prime_norm_half_lottery_corners import floor_parity
from prime_norm_half_lottery_lifts import rotation, simple
from prime_norm_half_lottery_sines import pair_sum, prefixes, prescribed
from prime_norm_half_lottery_unpaired import conic, graph


@dataclass(frozen=True)
class Section:
    scale: int
    slope: int
    offset: int

    def point(self, z, r):
        t = self.scale
        return t*z, self.offset+t*self.slope*z+t*t*r

    def value(self, z, r):
        x, y = self.point(z, r)
        value, remainder = divmod(conic(-x, y), self.scale**2)
        assert not remainder
        return value

    def root(self, z, size):
        if size == 1:
            return 0
        _, y = self.point(z, 0)
        constant = self.value(z, 0)
        return simple(24*self.scale**2, 48*y+9, constant, constant % 2, size)

    def child(self):
        t = self.scale
        constant = self.value(0, 0)
        inverse = pow(48*self.offset+9, -1, 4)
        shift = -constant*inverse % 4
        step = (constant-self.value(1, 0))*inverse % 4
        assert step in (1, 3)
        step = 1 if step == 1 else -1
        offset = (self.offset+t*t*shift+2*t*t) % (4*t*t)-2*t*t
        return Section(2*t, self.slope+step*t, offset)


def parent_points(parent, child, z, r, size):
    """Solve the two-root quadratic in the current chart, keeping both lifts."""
    t = parent.scale
    step = (child.slope-parent.slope)//t
    offset = (child.offset-parent.offset)//(t*t)+4*r
    left = parent.value(-1, offset-step)
    right = parent.value(1, offset+step)
    linear = (right-left)//2
    square = (right+left)//2-parent.value(0, offset)
    assert linear % 4 == square % 4 == 2
    half = size//2
    even = 2*z
    odd = (-(linear//2)*pow(square//2, -1, half)-even) % half
    for x in (even, odd, even+half, odd+half):
        yield x, (step*x+offset) % size


@dataclass(frozen=True)
class Move:
    """An affine isometry with a single odd denominator."""
    a: int = 1
    b: int = 0
    c: int = 0
    d: int = 1
    u: int = 0
    v: int = 0
    denom: int = 1

    def reflect_input(self, slope):
        s = slope
        m = 3+4*s*s
        a, b, c, d = m-6, -8*s, -6*s, 6-m
        u = -(1+3*s)//2
        return Move(self.a*a+self.b*c, self.a*b+self.b*d,
                    self.c*a+self.d*c, self.c*b+self.d*d,
                    m*self.u+u*(self.a+s*self.b),
                    m*self.v+u*(self.c+s*self.d), self.denom*m)

    def apply(self, x, y, modulus):
        factor = pow(self.denom, -1, modulus)
        return ((self.a*x+self.b*y+self.u)*factor % modulus,
                (self.c*x+self.d*y+self.v)*factor % modulus)

    def direction(self, slope, modulus):
        factor = pow(self.denom, -1, modulus)
        return ((self.a+self.b*slope)*factor % modulus,
                (self.c+self.d*slope)*factor % modulus)


def inside(x, y, q):
    return int(0 < x <= q//4 and y < q//4)


def primitive(a, b):
    divisor = gcd(a, b)
    if a < 0 or a == 0 and b < 0:
        divisor = -divisor
    return a//divisor, b//divisor


def normal_tests(moves, section, denom, stats):
    t = section.scale
    normals = set()
    tags = set()
    slopes = Counter()
    good = 0
    for move in moves:
        a, b, c, d = move.a, move.b, move.c, move.d
        normals.update((primitive(a, b), primitive(c, d)))
        assert abs(a*d-b*c) == move.denom**2
        assert 3*a*a+4*c*c == 3*move.denom**2
        assert 3*b*b+4*d*d == 4*move.denom**2
        assert all(x*denom % move.denom == 0 for x in (a, b, c, d))
        assert 3*denom*move.u % move.denom == denom*move.v % move.denom == 0
        good += int(move.u*denom % move.denom == 0)
        tag, _ = move.apply(0, section.offset, t)
        tags.add(tag)
        dx, dy = move.direction(section.slope, t)
        assert dx % 2 == dy % 2 == 1
        slope = dy*pow(dx, -1, t) % t
        slopes[slope] += 1
    assert 2*good >= t and len(normals) == 2*t and len(tags) == t
    if t >= 4:
        assert slopes == Counter({s: 4 for s in range(1, t, 4)})
    stats["normals"] += len(normals)


def alias_test(q, section, move, z, r, stats):
    """Return the actual branch parity and the value from one high lift alone."""
    t = section.scale
    width = q//t
    x, y = move.apply(*section.point(z, r), q)
    dx, dy = move.direction(section.slope, t)
    direct = 0
    for i in range(t):
        u, v = (x+i*width*dx) % q, (y+i*width*dy) % q
        assert conic(-u, v) % q == 0
        direct ^= inside(u, v, q)
    stats["high lifts"] += t
    if t >= 8:
        slope = dy*pow(dx, -1, t) % t
        start = y//width-slope*((x-1)//width)
        length = t//4
        double = floor_sum(length, t, slope, start)-floor_sum(length, t, slope, start-length)
        single = floor_sum(2*length, t, slope, start-length)
        other = floor_sum(2*length, t, slope, start+length)
        assert direct == double % 2 == single % 2
        assert (single+other) % 2 == start % 2
        stats["single floors"] += 1
    return direct, inside(x, y, q)


def section_tests():
    stats = Counter()
    first_omission = None
    for j in range(4, 17, 2):
        q = 1 << j
        table = [None]*q
        for y, v in enumerate(graph(q)):
            table[-v % q] = inside(-v % q, y, q)
        reference = sum(table) % 2
        moves = [Move()]
        section = Section(1, 0, 0)
        size = q
        denom = 1
        counts = [sum(table)]
        while size > 1:
            child = section.child()
            t = child.scale
            b = child.slope
            denom *= (3+4*b*b)//gcd(3, b)
            moves += [move.reflect_input(b) for move in moves]
            normal_tests(moves, child, denom, stats)
            child_size = size//4
            actual = []
            seen = set()
            for z in range(child_size):
                r = child.root(z, child_size)
                assert child.value(z, r) % child_size == 0
                points = list(parent_points(section, child, z, r, size))
                bits = []
                for x, y in points:
                    assert section.value(x, y) % size == 0
                    seen.add(x)
                    bits.append(table[x])
                expected = sum(bits) % 2
                if sum(bits[:2]) % 2 != expected:
                    stats["second lifts needed"] += 1
                    if first_omission is None:
                        first_omission = j, t, z, r, points, bits
                total = omitted = 0
                for move in moves:
                    branch, first = alias_test(q, child, move, z, r, stats)
                    total ^= branch
                    omitted ^= first
                assert total == expected
                stats["one lift failures"] += int(total != omitted)
                actual.append(total)
            assert len(seen) == size and sum(actual) % 2 == reference
            stats["local bits"] += child_size
            counts.append(sum(actual))
            table, section, size = actual, child, child_size
            if j == 16:
                print("section", child, "normals", 2*t, "denominator bits", denom.bit_length())
        print("actual weights", j, counts)
    print("first omitted lift", first_omission)
    print("section checks", dict(stats))


def reflect(x, y, sign, period):
    constant = 1 if sign == 1 else -2
    other = (x+8*sign*y+constant)*pow(7, -1, period) % period
    return other, (y+sign*(x-other)) % period


def walk_tests():
    stats = Counter()
    for j in range(4, 17, 2):
        q = 1 << j
        n = q//2
        hits = {(-v % q, y) for y, v in enumerate(graph(q)) if inside(-v % q, y, q)}
        smaller = graph(n)
        current = (0, smaller.index(0))
        seen = set()
        counts = Counter()
        for _ in range(n):
            x, y = current
            assert conic(-x, y) % n == 0
            seen.add(current)
            plus, minus = (reflect(x, y, sign, n) for sign in (1, -1))
            assert reflect(*plus, 1, n) == reflect(*minus, -1, n) == current
            assert plus != current
            counts["loops"] += int(minus == current)
            if current in hits:
                counts["hits"] += 1
                counts["both"] += int(plus in hits and minus in hits)
                counts["isolated"] += int(plus not in hits and (minus not in hits or minus == current))
                counts["hit loops"] += int(minus == current)
            current = reflect(*minus, 1, n)
        assert len(seen) == n and counts["loops"] == 2 and counts["hits"] == len(hits)
        print("two reflections", j, dict(counts))
        stats["vertices"] += n
    print("walk checks", dict(stats))


def clip(polygon, a, b, c):
    """Clip by a*x+b*y+c >= 0 using exact rational intersections."""
    result = []
    for start, end in zip(polygon, polygon[1:]+polygon[:1]):
        u = a*start[0]+b*start[1]+c
        v = a*end[0]+b*end[1]+c
        if u >= 0:
            result.append(start)
        if (u >= 0) != (v >= 0):
            result.append(tuple((v*x-u*y)/(v-u) for x, y in zip(start, end)))
    return result


def area(polygon):
    return sum((x*w-y*z for (x, y), (z, w) in zip(polygon, polygon[1:]+polygon[:1])),
               Fraction(0))/2


def overlap(square, sign, offset):
    polygon = square
    for a, b, c in ((1, 8*sign, offset), (6*sign, -1, -sign*offset)):
        polygon = clip(polygon, a, b, c)
        polygon = clip(polygon, -a, -b, 7-c)
    return polygon


def area_tests():
    square = [(Fraction(x), Fraction(y)) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))]
    plus = [overlap(square, 1, a) for a in range(-8, 9, 2)]
    minus = [overlap(square, -1, b) for b in range(0, 17, 2)]
    assert sum(map(area, plus))/7 == sum(map(area, minus))/7 == Fraction(1, 3)
    both = sum(area(overlap(shape, -1, b)) for shape in plus for b in range(0, 17, 2))/49
    isolated = Fraction(1, 3)+both
    assert isolated == Fraction(8095, 18424)
    print("intersection and isolation", both, isolated)


def next_path(point, sign, side):
    """Choose three exterior lifts of the exact center and retain their integer numerators."""
    x, y = point
    constant = 1 if sign == 1 else -2
    raw = x+8*sign*y+constant
    start = (Fraction(119, 16)*side-raw)/(2*side)
    first = -(-start.numerator//start.denominator)
    for lift in range(first, first+3):
        u = (raw+2*side*lift)/7
        assert 17*side <= 16*u <= 31*side
        yield (u, y+sign*(x-u)), lift


def path_residues(depth, side):
    """Build one residue pair modulo 7^depth for every pair of exterior itineraries."""
    center = (Fraction(side, 2), Fraction(side, 2))
    paths = [(center, center, (), ())]
    for step in range(depth):
        children = []
        sign = (-1)**step
        for left, right, forward, backward in paths:
            for l, a in next_path(left, sign, side):
                for r, b in next_path(right, -sign, side):
                    children.append((l, r, forward+(a,), backward+(b,)))
        paths = children
    modulus = 7**depth
    residues = set()
    for left, right, forward, backward in paths:
        equations = []
        for start, choices in ((1, forward), (-1, backward)):
            row = (1, 0, 0)
            other = (0, 1, 0)
            for i, lift in enumerate(choices):
                sign = start*(-1)**i
                c = (1 if sign == 1 else -2)+2*side*lift
                u, v, w = (a+8*sign*b for a, b in zip(row, other))
                new = (u, v, w+7**i*c)
                other = tuple(7*b+sign*(7*a-x) for a, b, x in zip(row, other, new))
                row = new
            equations.append(row)
        (a, b, c), (d, e, f) = equations
        inverse = pow(a*e-b*d, -1, modulus)
        x = (b*f-c*e)*inverse % modulus
        y = (c*d-a*f)*inverse % modulus
        residues.add((x, y))
        for start, choices in ((1, forward), (-1, backward)):
            u, v = x, y
            for i, lift in enumerate(choices):
                sign = start*(-1)**i
                c = (1 if sign == 1 else -2)+2*side*lift
                first, rem = divmod(u+8*sign*v+c, 7)
                assert not rem
                u, v = first, v+sign*(u-first)
    assert len(residues) == 9**depth
    return residues


def exterior_tests():
    j = 22
    q = 1 << j
    side = q//4
    half = q//2
    center = side//2
    points = []
    for y in range(center-side//32, center+side//32):
        value = 24*y*y+9*y+1
        x = simple(18, 3, value, value % 2, q)
        if center-side//32 <= x < center+side//32:
            points.append((x, y))
    for depth in range(1, 4):
        residues = path_residues(depth, side)
        modulus = 7**depth
        covered = [(x, y) for x, y in points if (x % modulus, y % modulus) in residues]
        assert covered
        for point in covered:
            for start in (1, -1):
                other = point
                for i in range(depth):
                    other = reflect(*other, start*(-1)**i, half)
                    assert side < other[0] < half
        print("exterior", depth, "classes", len(residues), "central", len(points), "covered", len(covered))


def physical_tests():
    assert 49**2 < 2**5*9**2
    assert 49**3 < 2**17
    for j in (110_730_998, 166_096_016):
        k = 2048
        low = j//20
        high = j//128
        margin = j//2-130-3*k-10*(k*k+3*k)-2*low-2*high
        assert margin > 0 and j+1 < 2**28
        depth = j//12
        assert 3*(j//2-83) > 17*depth
        assert 100*(2*j-26-5*depth) > 158*j
        print("physical", j, "low", low, "high", high, "circle margin", margin, "walk length", depth)


def terminal_rows(m):
    """One rotated point and one long inversion per pair of horizontal classes."""
    q = 4*m*m
    bits = 8*m
    origin = -pow(3, -1, 4*q)
    for i, (v, y) in enumerate(rotation(origin, 2*m)):
        x = -v % q
        y %= q
        top = -(12*x+1) % bits
        bottom = (16*y+3) % bits
        both = pow(top*bottom, -1, bits)
        derivative = top*top*both % bits
        slope = (derivative+2*m) % (4*m)
        inverse = (bottom*bottom*both+2*m) % (4*m)
        other_y = (y+derivative*(m//2)+6*(m//2)**2) % q
        first = (y//m-slope*((x-1)//m)) % (4*m)
        second = (other_y//m-(slope+2*m)*((x+m//2-1)//m)) % (4*m)
        yield slope, inverse, first, second
        if i+1 == m//2:
            break


def interval(m, slope, inverse, first, second, shorten):
    """Return a single crossing interval, potentially reflected or transposed."""
    correction = ((slope+second)//2) % 2
    period = 2*m
    if not shorten:
        length = (second-first) % (4*m)
        return length, -inverse, -inverse*(first+1-m), correction ^ (length % 2)

    best = None
    for a, back, left, right in ((slope, inverse, first, second),
                                  (inverse, slope, -inverse*first, -inverse*second)):
        for end in (right, a-1-right):
            delta = (end-left+m) % period-m
            distance = abs(delta)
            if best is not None and distance >= best[0]:
                continue
            turns = (end-left-delta)//period
            bit = (correction+turns*end+distance) % 2
            start = left+min(0, delta)+1-m
            best = distance, -back, -back*start, bit
    return best


def terminal_bit(m, shorten=True, stats=None):
    answer = 0
    for row in terminal_rows(m):
        count, slope, offset, bit = interval(m, *row, shorten)
        if stats is not None:
            stats["length"] += count
        answer ^= bit ^ floor_parity(count, 2*m, slope, offset, stats)
    return answer


def original_bit(m, stats=None):
    h = 2*m.bit_length()-1
    rows = prefixes(h, prescribed(h))
    if stats is None:
        return pair_sum(rows, Counter())[0]
    answer = 0
    for i in range(m//2):
        b, _, _, back = rows[i]
        end = rows[i+m//2][0]
        count = (end-b) % (4*m)
        answer ^= floor_parity(count, 2*m, back, back*(b+1), stats)
        answer ^= end*(end+1)//2 % 2
        stats["length"] += count
    return answer


def quarter(m, slope, offset):
    return floor_sum(2*m, 4*m, slope, offset-m) % 2


def terminal_tests():
    checks = Counter()
    for m in (8, 16, 32, 64):
        for a in range(1, 4*m, 4):
            back = pow(a, -1, 4*m)
            for b in range(4*m):
                direct = sum((a*i+b) % (4*m) < m for i in range(m)) % 2
                assert direct == quarter(m, a, b) == quarter(m, a, a-1-b)
                assert direct == quarter(m, back, -back*b)
                assert direct ^ quarter(m, a, b+2*m) == b % 2
                assert direct ^ quarter(m, a+2*m, b) == ((a+b)//2) % 2
                checks["symmetry inputs"] += 1
    for j in range(8, 25, 2):
        m = 1 << (j//2-1)
        for a, back, b, c in terminal_rows(m):
            assert a*back % (4*m) == 1 and a % 4 == 1
            expected = quarter(m, a, b) ^ quarter(m, a+2*m, c)
            for shorten in (False, True):
                count, slope, offset, bit = interval(m, a, back, b, c, shorten)
                assert bit ^ (floor_sum(count, 2*m, slope, offset) % 2) == expected
                if shorten:
                    trace = Counter()
                    floor_parity(count, 2*m, slope, offset, trace)
                    loss = m.bit_length()-max(1, count).bit_length()
                    missing = full_length(2*m, slope)-trace["levels"]
                    assert 0 <= missing <= 2*loss+6
                    checks["early stops"] += int(missing > 0)
            checks["terminal pairs"] += 1
        costs = [Counter() for _ in range(3)]
        old = original_bit(m, costs[0])
        assert old == terminal_bit(m, False, costs[1]) == terminal_bit(m, True, costs[2])
        print("terminal bit", j, old, "lengths", [x["length"] for x in costs],
              "divisions", [x["divisions"] for x in costs])
    for method, args in ((original_bit, (m,)), (terminal_bit, (m, False)), (terminal_bit, (m, True))):
        times = []
        for _ in range(3):
            start = process_time_ns()
            assert method(*args) == old
            times.append((process_time_ns()-start)/1e6)
        print(method.__name__, args, "CPU ms", median(times), times)
    print("terminal checks", dict(checks))


def full_length(modulus, slope):
    """Include the possible final floor call with modulus one and zero remainder."""
    n, r = modulus, slope % modulus
    length = 1
    while r:
        n, r = r, n % r
        length += 1
    return length


def length_tests():
    checked = 0
    for w in range(3, 15):
        n = 1 << w
        total = 0
        for a in range(1, n, 2):
            length = full_length(n, a)
            assert abs(length-full_length(n, -a)) <= 1
            assert abs(length-full_length(n, pow(a, -1, n))) <= 2
            if a % 4 == 1:
                total += length
            checked += 1
        assert 16*(total-n//4) >= n//4*(3*w-2)
    for j in (110_730_998, 166_096_016):
        w = j//2
        assert 8*w*1000 < 1 << 42
        assert 19_001*16*500_000 < 1000*(3*w-2)-18_001*16
    print("ordinary Euclidean lengths", checked)


def root_data(x, m, swapped):
    modulus = 4*m*m
    if swapped:
        c = 24*x*x+9*x+1
        y = simple(18, 3, c, c % 2, modulus)
        top, bottom = 16*x+3, 12*y+1
    else:
        c = 18*x*x+3*x+1
        y = simple(24, 9, c, c % 2, modulus)
        top, bottom = 12*x+1, 16*y+3
    inverse = pow(bottom, -1, 4*m)
    return y, -top*inverse % (4*m), inverse**3


def smooth_phase(x, m, swapped):
    value, derivative, _ = root_data(x, m, swapped)
    return ((derivative-1)*(m//2)-m*m//2-2*(value-int(swapped))) % (m*m)


def distribution_tests():
    stats = Counter()
    for d in range(3, 12):
        m = 1 << d
        for swapped in (False, True):
            base = int(not swapped)
            values = set()
            for x in range(base, base+m//2):
                y, derivative, _ = root_data(x, m, swapped)
                other = root_data(x+m//2, m, swapped)[0]
                b = (y-int(swapped))//m
                c = (other-int(swapped))//m
                carry = int((y-int(swapped)) % m >= m//2)
                delta = (derivative-1)//2+m//2+carry
                assert (c-b-delta) % m == 0
                values.add((derivative-1)//2 % m)
                phase = smooth_phase(x, m, swapped)
                error = ((derivative-1-b-c)*m-phase+m*m//2) % (m*m)-m*m//2
                assert abs(error) < 2*m
                if not swapped:
                    for v, offset in ((y, b), (other, c)):
                        inverse = root_data(v % m, m, True)[0]
                        assert (derivative*((inverse-1)//m)+offset) % m == 0
                        stats["transposes"] += 1
                stats["phases"] += 1
            assert values == set(range(0, m, 2))
    for d in (15, 18):
        m = 1 << d
        step = 1 << ((2*d+2)//3)
        length = m//(2*step)
        for swapped in (False, True):
            classes = Counter()
            for u in range(step):
                x = u+int(not swapped)
                coefficient = root_data(x, m, swapped)[2] % length**2
                classes[coefficient] += 1
                a, b, c = (smooth_phase(x+i*step, m, swapped) for i in range(3))
                assert (c-2*b+a+8*coefficient*step**2) % (m*m) == 0
                stats["curvatures"] += 1
            period = 4 if swapped else 16
            assert len(classes) == length**2//period
            assert len(set(classes.values())) == len({c % period for c in classes}) == 1
    for j in (110_730_998, 166_096_016):
        d = j//2-1
        exponent = d//3-1
        assert 1+32*(1+2*exponent) < 2**32
        assert exponent > 432 and d > 128
    print("distribution checks", dict(stats))


if __name__ == "__main__":
    section_tests()
    walk_tests()
    area_tests()
    exterior_tests()
    physical_tests()
    terminal_tests()
    distribution_tests()
    length_tests()
