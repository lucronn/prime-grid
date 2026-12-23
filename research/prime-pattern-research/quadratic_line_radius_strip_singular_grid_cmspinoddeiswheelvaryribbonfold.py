"""Projected tape, shift rank, affine prices and joint lattice checks."""

from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydissect import rank
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest import BITS, LOG_HI, LOG_LO
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import prime
from structure import primes_through
from theta_decode import Field, decode, moments


def directed():
    small = [p for p in primes_through(193) if p > 3]
    assert prod(small) > 1 << 250
    ratio = prod(F(p, p-1) for p in small[:-1])
    assert ratio < F("3.175")
    assert 6/(18*LOG_LO) < F(".481") and 6*ratio/(55*LOG_LO) < F(".5")
    print("AP factors", float(ratio), "dyadic cap", float(6/(176*LOG_LO)))
    gap = prod(1+F(1, p*(p-1)) for p in small if p <= 97)*F("1.00355")
    assert gap+F(".0011") < F("1.116")
    print("C=1 uniform factor", float(gap))
    pi_upper = F("3.14159265358980")
    mass = pi_upper**2/9
    rate = 3/((BITS-33)*LOG_LO)
    false_rate = 3/((BITS-289)*LOG_LO)
    for size, capacity, multiplier in ((1 << 27, 4, "1.011"), (1 << 27, 4, "1.116"),
                                       (3 << 25, 3, "1.011"), (3 << 25, 3, "1.006")):
        mean = size*(3/(BITS*LOG_HI)-F(1, 1 << 1000))
        pairs = F(multiplier)*comb(size, 2)*rate**2
        false = size*(false_rate*(mass-1)+F(1, 1 << 126))
        if capacity == 4:
            lower = (2*mean-mass*pairs)/3
        else:
            lower = (3*mean-2*mass*pairs)/4
        net = lower-F(".002002")
        assert net > F(".5")
        print("Width", size, "capacity", capacity, "factor", multiplier,
              "mixed net", float(net), "false upper", float(false))


def shift_test(words):
    # Flatten each field coordinate into binary columns. The cyclic shift's
    # minimal polynomial is a power of x+1 over either coefficient field.
    n = len(words)
    assert n & (n-1) == 0
    width = max(1, max(words).bit_length())
    packed = sum(v << (width*i) for i, v in enumerate(words))
    mask = (1 << (n*width))-1
    rotations = []
    for _ in range(n):
        rotations.append(packed)
        packed = ((packed << width) & mask) | (packed >> (width*(n-1)))
    dimension = rank(rotations)
    # Read the order at x=1 by substitution x -> x+1 and Lucas's theorem.
    transformed = list(words)
    step = 1
    while step < n:
        for i in range(n):
            if i & step:
                transformed[i-step] ^= transformed[i]
        step *= 2
    first = next((i for i, value in enumerate(transformed) if value), n)
    assert dimension == n-first
    period = 1 << (max(1, dimension)-1).bit_length()
    assert words == words[period:]+words[:period]
    return dimension


def miniature():
    assert shift_test([0]*32) == 0
    assert shift_test([1, 2, 4, 8]*8) == 4
    assert shift_test([0]*31+[1]) == 32
    field = Field(8)
    generator = field.generator()
    stats = Counter()
    dimensions = []
    for n, capacity in ((6, 3), (8, 4)):
        for stride in (67, 69, 71):
            words = []
            flags = []
            for h in range(32):
                center = 96*((n-1)*stride+2*h)+79
                assert center//(96*stride) == n-1
                row = [center-96*stride*i for i in range(n)]
                marks = tuple(i for i, value in enumerate(row) if ordinary(value))
                true = {i for i, value in enumerate(row) if prime(value)}
                assert true.issubset(marks)
                flags.append(true)
                values = moments(field, generator, marks, capacity)
                words.append(sum(value << (8*j) for j, value in enumerate(values)))
                if len(marks) <= capacity:
                    assert decode(field, generator, values) == marks
                    stats["decoded"] += 1
                    stats["successful rows"] += bool(true)
                stats["nonzero words"] += bool(words[-1])
                stats["rows"] += 1
            dimensions.append(shift_test(words))
            for period in (1, 2, 4, 8, 16, 32):
                count = 0
                for low in range(period):
                    group = flags[low::period]
                    best = max(sum(i in hits for hits in group) for i in range(n))
                    count += best
                assert count <= sum(bool(hits) for hits in flags)
                stats["partition optima"] += 1
                stats["strict"] += count < sum(bool(hits) for hits in flags)
    assert stats["successful rows"] <= stats["nonzero words"]
    print("Finite heights", dict(stats), "cyclic dimensions", dimensions)


def lattice(unit, dilation, bound, n, q, stride):
    j = unit//2
    ratio = dilation//unit
    period = j//ratio
    scale = 6*dilation
    height = scale*(n-1)*stride+5*dilation-1
    low = q*stride % j
    c = 3*ratio*low
    assert dilation*j % (unit*unit) == 0 and 2*period <= stride
    expected = [set() for _ in range(2*period)]
    for k, hits in enumerate(expected):
        for i in range(n):
            target = q*(height+scale*(k-stride*i))
            assert 0 < target < (unit*bound)**2
            for b in range(1, isqrt(target//6)+1, 2):
                a = isqrt(target-6*b*b)
                if a and a*a+6*b*b == target:
                    hits.add((a, b, i))
            assert sum(index == i for _, _, index in hits) % 2 == ordinary(target//q)
    observed = [set() for _ in expected]
    stats = Counter()
    for r in range(1, unit, 2):
        inverse = pow(r, -1, j)
        for s in range(1, unit, 2):
            base, remainder = divmod(q*height-r*r-6*s*s, 2*unit)
            if remainder:
                continue
            stats["charts"] += 1
            chart_count = 0
            for k in range(period):
                rhs = base+3*ratio*q*k
                assert 3*ratio*q*period % j == 0
                count = 0
                for i in range(n):
                    for v in range(bound):
                        start = (rhs-6*s*v-c*i)*inverse % j
                        for u in range(start, bound, j):
                            count += 1
                            a, b = r+unit*u, s+unit*v
                            diff = a*a+6*b*b+q*scale*stride*i-q*(height+scale*k)
                            assert diff % (unit*unit) == 0
                            lift, rem = divmod(diff, q*scale*period)
                            if not rem and lift in (0, 1):
                                observed[k+lift*period].add((a, b, i))
                chart_count += count
                stats["multiple cells"] += count > 1
            assert chart_count*ratio == bound*bound*n
            stats["feasible"] += chart_count
    assert stats["charts"] == unit and observed == expected
    print("Charts", unit, dict(stats), "true points", sum(map(len, observed)))


if __name__ == "__main__":
    directed()
    miniature()
    lattice(32, 64, 32, 4, 25, 17)
    lattice(128, 256, 4, 2, 1, 65)
