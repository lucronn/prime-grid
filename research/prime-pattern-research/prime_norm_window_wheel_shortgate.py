"""Short residual tests on the high-filter lattice. Only run miniature grids."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import isqrt

import prime_norm_window_wheel_skipblocks as blocks


STATS = Counter()


def floor_sum(n, modulus, slope, start):
    """Sum floor((start+i*slope)/modulus) for i from 0 through n-1."""
    total = 0
    while True:
        q, slope = divmod(slope, modulus)
        b, start = divmod(start, modulus)
        total += n*(n-1)//2*q+n*b
        height = slope*n+start
        if height < modulus:
            return total
        n, start = divmod(height, modulus)
        modulus, slope = slope, modulus


def occurrences(seed, code, bits, crop, ranks):
    a, b = seed
    modulus = 1 << (bits+crop)
    start = a-(code << crop)
    return (floor_sum(ranks, modulus, b, start)
            -floor_sum(ranks, modulus, b, start-(1 << crop)))


def direct(seed, i, bits, crop):
    return ((seed[0]+i*seed[1]) >> crop) % (1 << bits)


@dataclass
class ShortGate:
    """Only short coefficients and loop bounds are available in this object."""
    digit: int
    bits: int
    words: tuple
    projection: tuple
    interval: tuple
    inequalities: tuple
    numerator: tuple
    quotient: tuple
    estimate: tuple

    def line(self, panel):
        d = self.digit
        ax, bx, ay, by = self.words
        x = (ax+bx*panel) % d
        y = (ay+by*panel+d//2) % d-d//2
        if not self.projection[0] <= y <= self.projection[1]:
            return None
        if self.interval:
            # J periods of 2^bits followed by a short prefix. Only the
            # nonzero flag for J is needed before a pass.
            low, full, tail, remainder = self.interval
            gap = (x-low) % d
            count = (1 << self.bits) if full else tail+(gap <= remainder)
            return low+gap, y, count
        limit = 2*d*d
        low, high = -limit, limit
        for test in self.inequalities:
            low, high = blocks.apply((low, high), test, y)
            if low > high:
                return None
        first = low+(x-low) % d
        return first, y, max(0, (high-first)//d+1)

    def code(self, x, y, panel):
        d = self.digit
        modulus = d << self.bits
        u0, p, s, b0, q, t = self.numerator
        u = (u0+p*x+s*y) % modulus
        b = (b0+q*x+t*y) % modulus
        assert u % d == b % d == 0
        e0, ex, ey = self.quotient
        value = e0+ex*x+ey*y+d*(2*(u//d)**2+9*(b//d)**2)
        assert (value-panel) % d == 0
        return ((value-panel)//d) % (1 << self.bits)

    def rank(self, x, y):
        scale, ratio, a0, ax, ay, b0, bx, by = self.estimate
        a = a0+ax*x+ay*y
        b = b0+bx*x+by*y
        num = ratio*(2*a*a+9*b*b)
        den = scale*scale
        i, fraction = divmod(num, den)
        if 8*fraction < 7*den or 32*fraction > 31*den:
            i = -1
        return i, num, den

    def decide(self, x, y, panel, seed, crop, ranks):
        code = self.code(x, y, panel)
        if self.interval:
            return occurrences(seed, code, self.bits, crop, ranks) > 0
        i, _, _ = self.rank(x, y)
        return 0 <= i < ranks and code == direct(seed, i, self.bits, crop)


def compile_gate(v, width, d, common, stride, z0, usual_bits, line_bits):
    """Full-width work once per low vertical, before inspecting the panel."""
    h = v//d
    n0 = blocks.low_root(common-z0*(9*z0-2), v.bit_length()-1)
    alpha, beta = 4*n0+1, 18*z0-2
    inv = pow(alpha, -1, v)
    e = (blocks.norm(n0, z0)-common)//v
    origin = -e*inv % v
    p, q, s, t = blocks.basis(-beta*inv % v, v)
    ax, a0 = divmod(t*origin, h)
    ay, c0 = divmod(-q*origin, h)
    u0, ru = divmod(p*a0+s*c0, h)
    b0, rb = divmod(q*a0+t*c0, h)
    assert ru == rb == 0
    radius = (abs(q)*width+abs(p)*(width//2))//2
    assert 2*radius < v
    first = blocks.ceildiv(-radius-c0, h)
    last = (radius-c0)//h
    bounds = []
    for offset, left, right, size in ((u0, p, s, width), (b0, q, t, width//2)):
        bounds.append((left, right, d*(size//2-1)-offset))
        bounds.append((-left, -right, d*(size//2)+offset))
    interval = inequalities = estimate = ()
    low = high = 0
    if first >= last:
        bits = line_bits
        low, high = -v*(width+1), v*(width+1)
        for left, right, bound in bounds:
            low, high = blocks.restrict((low, high), left, bound-right*first)
        if low > high:
            first, last = 1, 0
        count, remainder = divmod(max(0, high-low), d)
        periods, tail = divmod(count, 1 << bits)
        interval = (low % (d << bits), periods > 0, tail, remainder)
    else:
        bits = usual_bits
        limit = 2*d*d
        inequalities = tuple(blocks.short(*bound, limit) for bound in bounds)
        length = v*width
        ratio, rem = divmod(length*length, stride)
        assert rem == 0 and ratio <= 1 << 20
        scale = (1+2*limit) << 32
        estimate = (scale, ratio, (4*(n0+h*u0)+1)*scale//(4*length),
                    h*p*scale//length, h*s*scale//length,
                    (9*(z0+h*b0)-1)*scale//(9*length),
                    h*q*scale//length, h*t*scale//length)
    modulus = d << bits
    raw = (d*e+alpha*u0+beta*b0, alpha*p+beta*q, alpha*s+beta*t)
    assert all(term % v == 0 for term in raw)
    quotient = tuple((term//v) % modulus for term in raw)
    numerator = tuple(term % modulus for term in (u0, p, s, b0, q, t))
    words = ax % d, t*inv % d, ay % d, -q*inv % d
    gate = ShortGate(d, bits, words, (first, last), interval, inequalities,
                     numerator, quotient, estimate)

    def expand(x, y, period=0):
        """Only required on a pass. The oracle also expands misses for comparison."""
        if interval:
            x += low-interval[0]+period*modulus
            assert low <= x <= high
        u, rem = divmod(u0+p*x+s*y, d)
        b, rem2 = divmod(b0+q*x+t*y, d)
        assert rem == rem2 == 0
        return n0+v*u, z0+v*b

    def copies(x):
        if not interval:
            return 1
        return 1+(high-low+interval[0]-x)//modulus

    return gate, expand, copies


def grids(v, width, d, high_bits):
    stride = v*v << (high_bits+4)
    common = (8*stride)//9+17+v
    panels = (0, 1, d-1, 1)
    ranks, crop = 3, 2
    mask = (1 << (high_bits+crop))-1
    seeds = [((7+5*k) & mask, (11+7*k) & mask) for k in panels]
    starts = [common+v*v//d*k for k in panels]
    labels = [[17+72*(start+i*stride+v*v*direct(seed, i, high_bits, crop))
               for i in range(ranks)] for start, seed in zip(starts, seeds)]
    length = width*v
    assert max(map(max, labels)) < min((6*length-3)**2, 2*(18*(length//4)-2)**2)
    xmap = defaultdict(list)
    for n in range(-length//2, length//2):
        square = (12*n+3)**2
        xmap[square % (72*v)].append((n, square))
    expected, actual = Counter(), Counter()
    stats = Counter()
    for z0 in range(v):
        gate, expand, copies = compile_gate(v, width, d, common, stride, z0, 1, high_bits)
        oracle = defaultdict(set)
        for b in range(-width//4, width//4):
            z = z0+v*b
            vertical = 2*(18*z-2)**2
            for n, square in xmap[(17+72*common-vertical) % (72*v)]:
                label = square+vertical
                tag, rem = divmod((label-17)//72-common, v*v//d)
                if not rem:
                    oracle[tag % d].add((n, z))
        for j, (panel, seed, start) in enumerate(zip(panels, seeds, starts)):
            line = gate.line(panel)
            if line:
                lo, y, count = line
            seen = set()

            def oracle_expansions():
                if not line:
                    return
                for index in range(count):
                    x = lo+d*index
                    keep = gate.decide(x, y, panel, seed, crop, ranks)
                    code = gate.code(x, y, panel)
                    for period in range(copies(x)):
                        yield x, keep, code, expand(x, y, period)

            for x, keep, code, (n, z) in oracle_expansions():
                seen.add((n, z))
                label = (12*n+3)**2+2*(18*z-2)**2
                value = (label-17)//72
                rank, residue = divmod(value, stride)
                assert (value-start) % (v*v) == 0
                assert code == ((value-start)//(v*v)) % (1 << gate.bits)
                if gate.interval:
                    stats["line"] += 1
                    assert keep == any(code == direct(seed, i, gate.bits, crop) for i in range(ranks))
                else:
                    stats["box"] += 1
                    predicted, num, den = gate.rank(x, y)
                    assert 32*abs(num*stride-value*den) < den*stride
                    assert predicted == -1 or predicted == rank
                    assert keep == (0 <= predicted < ranks and
                                    code == direct(seed, rank, gate.bits, crop))
                stats["pass"] += keep
                lost = blocks.ceildiv(gate.quotient[1]*x, d)
                stats["wrong linear"] += (code-lost) % (1 << gate.bits) != code
                if rank < ranks and label == labels[j][rank]:
                    assert keep
                    actual[j, rank, n, z] += 1
                    stats["negative"] += n < 0 or z < 0
                    stats["frozen"] += residue != (labels[j][0]-17)//72
            assert seen == oracle[panel]
    for j, row in enumerate(labels):
        for i, label in enumerate(row):
            for z in range(-length//4, length//4):
                square = label-2*(18*z-2)**2
                if square <= 0:
                    continue
                x = isqrt(square)
                if x*x == square:
                    n = (x-3)//12 if x % 12 == 3 else (-x-3)//12
                    expected[j, i, n, z] += 1
    assert expected == actual
    stats["hits"] = sum(expected.values())
    print("grid", v, dict(stats))
    STATS.update(stats)


def long_line(v, width, bits):
    """Force slope zero, hundreds or quintillions of points, one short period."""
    d = 8
    z0 = pow(9, -1, v)
    stride = v*v << (bits+6)
    common = (stride//(9*v*v)*8)*(v*v)+blocks.norm(0, z0)
    gate, expand, multiplicity = compile_gate(v, width, d, common, stride, z0, 1, bits)
    assert gate.interval
    lo, y, count = gate.line(0)
    assert count == 1 << bits and gate.interval[1]
    ranks, crop = 3, 2
    first_code = (blocks.norm(0, z0)-common)//(v*v) % count
    seeds = ((13, 7), (first_code << crop, 7))
    kept = [0, 0]
    total = 0
    for index in range(count):
        x = lo+index*d
        copies = 1+(width//2-1-index)//count
        assert copies == multiplicity(x)
        passed = [gate.decide(x, y, 0, seed, crop, ranks) for seed in seeds]
        for repeat in {0, copies//2, copies-1}:
            n, z = expand(x, y, repeat)
            value = blocks.norm(n, z)-common
            assert value % (v*v) == 0 and n == 0
            code = value//(v*v) % count
            assert code == gate.code(x, y, 0)
            for decision, seed in zip(passed, seeds):
                assert decision == any(code == direct(seed, i, bits, crop) for i in range(ranks))
        total += copies
        for j, decision in enumerate(passed):
            kept[j] += decision*copies
    assert total == width//2 and kept[0] < total and kept[1] > 0
    print("line", total, "short decisions", count, "kept", kept)


def membership():
    count = tied = 0
    for bits in (1, 2, 3):
        for crop in (0, 2):
            for a in range(8):
                for b in range(8):
                    for size in (1, 3, 7):
                        values = Counter(direct((a, b), i, bits, crop) for i in range(size))
                        for code in range(1 << bits):
                            assert occurrences((a, b), code, bits, crop, size) == values[code]
                            count += 1
                            tied += values[code] > 1
    print("membership", count, "tied", tied)
    assert tied


if __name__ == "__main__":
    membership()
    grids(512, 16, 4, 1)
    grids(2048, 32, 8, 3)
    assert all(STATS[key] for key in ("box", "line", "wrong linear", "negative", "frozen"))
    long_line(1 << 16, 124, 3)
    long_line(1 << 144, 1 << 64, 6)
