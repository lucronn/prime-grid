"""Integer inversion of the primitive spectrum and the last two physical lifts."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph import graph, phase
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import components, levels
from structure import primes_through


def direction_weight(j, value):
    period = 1 << j
    if j % 2:
        return int(value == 0)-int(value == period//2)
    if value % (period//8):
        return 0
    return (0, 1, 0, -1, 0, -1, 0, 1)[value//(period//8)]


def blocks(j, chart, stats):
    period = 1 << j
    k = (j+3)//2
    block = 1 << k
    exponent = 3*(j-2)//2
    _, origin = graph(0, 0, 0, chart, period)
    start = tuple(t*pow(origin[3], -1, 8) % 8 for t in origin[:3])
    directions = []
    for high in product(range(period//8), repeat=3):
        freq = tuple(lo+8*x for lo, x in zip(start, high, strict=True))
        label = tuple(x % block for x in freq)
        directions.append((freq, phase((*freq, 1), chart, j), label))
    totals = Counter()
    for u in product(range(block//8), repeat=3):
        root, grad = graph(*u, chart, period)
        raw = tuple(t*pow(grad[3], -1, block) % block for t in grad[:3])
        shift = block//2 if j % 2 else 0
        active = ((raw[0]-shift) % block, (raw[1]-shift) % block, raw[2])
        for gap in (0, period//2, 1):
            s = (root+gap) % period
            signed = Counter()
            for freq, offset, label in directions:
                linear = sum(t*x for t, x in zip(freq, u, strict=True))
                signed[label] += direction_weight(j, (offset-linear-s) % period)
            sign = int(gap == 0)-int(gap == period//2)
            expected = Counter({active: sign*(1 << (exponent-1))})
            assert signed == expected
            scaled = int(gap != 1)*(1 << (exponent-1))+sum(signed.values())
            assert scaled == (1 << exponent)*int(gap == 0)
            stats["off by shift"] += int(gap != 1 and signed[raw] != expected[active])
            stats["points"] += 1
            stats["directions tested"] += len(directions)
            totals[gap] += scaled
    assert totals[0] == (block//8)**3*(1 << exponent)
    stats["directions generated"] += len(directions)


def physical(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride = size//q
    period = 1 << (d-2)
    series = factor(size//2-1)
    counts = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        shell = coefficients(series, y)[0]
        reached = 0
        for x0 in range(1, stride, 4):
            norm = 2*y*y-x0*x0
            if (norm+1) % (2 << d) != 1 << d or gcd(norm, wheel) > 1:
                continue
            counts["starts"] += 1
            by_slot = defaultdict(Counter)
            for address, mass in shell.items():
                i, v = divmod(address-(x0-1)//4, stride//4)
                if v >= period:
                    continue
                reached += mass
                x = 4*address+1
                value = (x*x-2*y*y-1)//8+period//2
                assert (value % period == 0) == (v == 0)
                assert (value % (period//2) == 0) == (v in (0, period//2))
                by_slot[i][v] += mass
            exact, half = [], []
            for i, row in by_slot.items():
                wanted, other = row[0], row[period//2]
                coarse = wanted+other
                correction = wanted-other
                assert coarse+correction == 2*wanted
                assert abs(correction) <= coarse
                counts["high window"] += sum(row.values())
                counts["full"] += wanted
                counts["other"] += other
                counts["coarse"] += coarse
                counts["nonzero correction"] += int(correction != 0)
                if wanted % 2:
                    exact.append(i)
                if coarse % 2:
                    half.append(i)
            before, after = levels(half, 4*q), levels(exact, 4*q)
            counts["nodes"] += len(after)
            counts["coarse parity errors"] += sum(a != b for a, b in zip(before, after, strict=True))
        assert reached <= sum(shell.values())
    return counts


def bounds():
    k, d, ell = 166490646, 111490646, 255
    j = d-2
    log_starts = 2*k-d-23
    # Log bounds rounded up for each frequency remainder.
    residue_power = 3*j+5+4*27-3*k/4
    main = 2*k-j-ell+3
    bad = main+1+27+1+2+9-log_starts
    expectation = 2*k-(j-1)+1+2+9-log_starts
    assert d+2 < 2**27 and residue_power < main-11000000
    assert bad == -187 and expectation == 38
    print("Error exponent, main, risk, expected coarse", residue_power, main, bad, expectation)
    scale = 3*(j-2)//2
    print("Signed denominator, log required directions", scale, scale-1-d-159)
    assert scale-1-d-159 == 55745157


def wheel_means():
    wheel = [p for p in primes_through(65536) if p >= 5 and (p <= 1024 or p % 8 in (1, 7))]
    fields = [q for p in wheel for q in components(p)]
    assert len(wheel) == 3352 and len(fields) == 6615
    assert prod(wheel).bit_length() == 47693
    for p in (5, 7, 17, 23):
        true = alias = 0
        for u, v, c, d in product(range(p), repeat=4):
            x2 = v*v+2*u*v-u*u-3*(d*d+2*c*d-c*c)
            y2 = u*u+v*v+3*(c*c+d*d)
            true += (x2*x2-2*y2*y2) % p != 0
            alias += ((x2-2)**2-2*y2*y2) % p != 0
        predicted = shifted = 1
        for q in components(p):
            chi = 1 if q % 3 == 1 else -1
            predicted *= (q-1)*(q-chi)
            shifted *= q*q-q+chi
        assert (true, alias) == (predicted, shifted)
        print("Local prime, true, shifted", p, true, alias)
    density = Fraction(prod(q-1 for q in fields), prod(fields))
    assert density > Fraction(18264, 100000)
    ratio = Fraction(prod(q-(1 if q % 3 == 1 else -1) for q in fields), prod(fields))
    shifted = Fraction(prod(q*q-q+(1 if q % 3 == 1 else -1) for q in fields),
                       prod(q*(q-1) for q in fields))
    r = Fraction(175, 1024)
    radial_change = Fraction(1, 1 << 22)
    assert (1+radial_change)**4-1+4*radial_change < (1-r*r)/(1 << 18)
    pi_lo = Fraction(3141592653589793, 10**15)
    pi_hi = pi_lo+Fraction(1, 10**15)
    unsieved = 386*3*65536*pi_hi**2*(1+r)*(1+Fraction(1, 1 << 16))/(12*density)
    assert unsieved < 401000000
    print("Annulus upper before local restrictions", float(unsieved))
    for name, factor in (("true", ratio), ("opposite", shifted), ("coarse", ratio+shifted)):
        coefficient = 65536*(1+r)*factor/9
        low = pi_lo**2*coefficient*(1-Fraction(1, 1 << 16))
        high = pi_hi**2*coefficient*(1+Fraction(1, 1 << 16))
        print(name, "per draw then 386 draws, outward to thousandths",
              low*1000//1, -(-high*1000//1), low*386000//1, -(-high*386000//1))
    assert high*386 < 65000000


if __name__ == "__main__":
    wheel_means()
    totals = Counter()
    for chart in product(range(2), repeat=2):
        for j in range(4, 8):
            blocks(j, chart, totals)
    assert totals["off by shift"]
    print("Block replay", dict(totals))
    physical_totals = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        physical_totals.update(physical(*shape))
    assert physical_totals["full"] == 17228 and physical_totals["nodes"] == 118960
    print("Physical replay", dict(physical_totals))
    bounds()
